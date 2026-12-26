import json
import threading
import time

import pandas as pd
import pytest

from lesath import gaia
from lesath.api import Answer, ArchiveError, Candidate, check_star
from lesath.tests.fake_archive import HERE, FakeArchive

SWINGING = 291555748  # also has one neighbour able to fake its dip
CULPRIT = 4999813
HEADER = (HERE / "field.csv").read_text().splitlines()[0]


@pytest.fixture
def archive(monkeypatch):
    fake = FakeArchive()
    monkeypatch.setattr(gaia, "TAP_URL", fake.url + "/tap")
    monkeypatch.setattr(gaia, "FILES_URL", fake.url + "/data")
    monkeypatch.setattr(gaia, "TIC_URL", fake.url + "/tic")
    monkeypatch.setattr(gaia, "RETRY_PAUSE", 0)
    monkeypatch.setattr(gaia, "POLL_PAUSE", 0)
    yield fake
    fake.close()


def candidate(tic_id, **changes):
    d = pd.read_csv(HERE / "candidates.csv").set_index("star")
    x = d.loc[f"TIC{tic_id}"]
    values = {
        "period_days": x.pl_orbper,
        "t0": x.pl_tranmid,
        "duration_hours": x.pl_trandurh,
        "depth": x.pl_trandep * 1e-6,
    }
    return Candidate(**(values | changes))


def run(tic_id, **kwargs):
    return check_star(tic_id, [candidate(tic_id)], **kwargs)


@pytest.mark.parametrize("want", json.loads((HERE / "expected.json").read_text()))
def test_fetched_stars_give_the_answers_of_the_experiment(archive, want):
    r = run(int(want["star"].removeprefix("TIC")))
    assert (r.star, r.gaia_source_id) == (want["star"], int(want["source_id"]))
    c = r.candidates[0]
    got = [a.answer is Answer.WARNING for a in (c.orbit, c.swing, c.neighbour)]
    assert got == [want["orbit"], want["swing"], want["neighbour"]]


def test_an_archive_that_is_down_is_an_error_and_not_an_answer(archive):
    archive.replies["velocities"] = [(503, "")]
    with pytest.raises(ArchiveError):
        run(SWINGING)
    assert archive.count("velocities") == gaia.TRIES


@pytest.mark.parametrize("kind", ["tic", "field", "orbits", "velocities"])
def test_one_failure_is_retried(archive, kind):
    normal = {
        "tic": None,
        "field": (HERE / "field.csv").read_text(),
        "orbits": (HERE / "orbits.csv").read_text(),
        "velocities": (HERE / "velocities/5505717481529404416.csv").read_text(),
    }[kind]
    if normal is None:
        x = pd.read_csv(HERE / "candidates.csv").set_index("star").loc[f"TIC{SWINGING}"]
        row = {"RA_orig": x.ra, "Dec_orig": x.dec, "Tmag": x.st_tmag}
        normal = json.dumps({"status": "COMPLETE", "data": [row]})
    archive.replies[kind] = [(500, "oops"), (200, normal)]
    assert run(SWINGING).candidates[0].answer is Answer.WARNING


@pytest.mark.parametrize("kind", ["tic", "field", "orbits", "velocities"])
def test_a_web_page_instead_of_data_is_an_error(archive, kind, tmp_path):
    archive.replies[kind] = [(200, "<html>Down for maintenance</html>")]
    with pytest.raises(ArchiveError):
        run(SWINGING, cache_dir=tmp_path)
    archive.replies.clear()
    assert run(SWINGING, cache_dir=tmp_path).candidates[0].answer is Answer.WARNING


def test_a_refused_request_is_not_repeated(archive):
    archive.replies["field"] = [(400, "bad query")]
    with pytest.raises(ArchiveError, match="bad query"):
        run(SWINGING)
    assert archive.count("field") == 1


def test_an_empty_file_is_asked_twice_and_means_no_data(archive, tmp_path):
    archive.replies["velocities"] = [(200, "")]
    r = run(SWINGING, cache_dir=tmp_path).candidates[0]
    assert r.swing.answer is Answer.NOT_ENOUGH_DATA
    assert archive.count("velocities") == 2
    run(SWINGING, cache_dir=tmp_path)
    assert archive.count("velocities") == 4  # an empty reply is never kept


def test_an_empty_table_is_an_error(archive):
    archive.replies["field"] = [(200, "")]
    with pytest.raises(ArchiveError):
        run(SWINGING)


def test_everything_else_is_fetched_only_once(archive, tmp_path):
    first = run(CULPRIT, cache_dir=tmp_path)
    before = len(archive.requests)
    assert run(CULPRIT, cache_dir=tmp_path) == first
    assert len(archive.requests) == before


def test_what_arrived_before_a_failure_is_kept(archive, tmp_path):
    archive.replies["orbits"] = [(503, "")]
    with pytest.raises(ArchiveError):
        run(SWINGING, cache_dir=tmp_path)
    archive.replies.clear()
    archive.requests.clear()
    run(SWINGING, cache_dir=tmp_path)
    assert archive.count("tic") == archive.count("field") == 0


def field_row(source_id, ra, dec, g_mag, grvs):
    values = {
        "source_id": source_id,
        "ra": ra,
        "dec": dec,
        "phot_g_mean_mag": g_mag,
        "external_apparent_grvs": grvs,
    }
    return ",".join(str(values.get(c, "")) for c in HEADER.split(","))


def test_a_faint_lonely_star_needs_no_files(archive):
    x = pd.read_csv(HERE / "candidates.csv").set_index("star").loc[f"TIC{SWINGING}"]
    row = field_row(5, x.ra, x.dec, x.st_tmag + 0.5, 14.1)
    archive.replies["field"] = [(200, f"{HEADER}\n{row}\n")]
    r = run(SWINGING).candidates[0]
    assert archive.count("velocities") == archive.count("brightness") == 0
    assert "too faint" in r.swing.reason
    assert r.neighbour.answer is Answer.NOTHING_FOUND


def test_two_possible_targets_end_the_search(archive):
    x = pd.read_csv(HERE / "candidates.csv").set_index("star").loc[f"TIC{SWINGING}"]
    rows = [field_row(i, x.ra, x.dec, x.st_tmag + 0.5, 10.0) for i in (5, 6)]
    archive.replies["field"] = [(200, "\n".join([HEADER, *rows]) + "\n")]
    r = run(SWINGING)
    assert r.candidates[0].answer is Answer.NOT_ENOUGH_DATA
    assert "two Gaia stars" in r.candidates[0].orbit.reason
    assert archive.requests == ["tic", "field"]


@pytest.mark.parametrize(
    "rows", [[], [{"RA_orig": 1.0, "Dec_orig": 1.0, "Tmag": None}]], ids=["unknown", "no Tmag"]
)
def test_a_star_the_tic_cannot_place_is_not_enough_data(archive, rows):
    archive.replies["tic"] = [(200, json.dumps({"status": "COMPLETE", "data": rows}))]
    r = run(SWINGING)
    assert r.candidates[0].answer is Answer.NOT_ENOUGH_DATA
    assert "TIC" in r.candidates[0].orbit.reason
    assert archive.requests == ["tic"]


def test_only_neighbours_able_to_fake_the_shallowest_dip_are_fetched(archive):
    check_star(CULPRIT, [candidate(CULPRIT, depth=0.9)])
    assert archive.count("brightness") == 0
    check_star(CULPRIT, [candidate(CULPRIT, depth=0.9), candidate(CULPRIT)])
    assert archive.count("brightness") > 0


def test_progress_keeps_coming_while_the_archive_is_slow(archive, monkeypatch):
    monkeypatch.setattr(gaia, "HEARTBEAT", 0.02)
    archive.gate.clear()
    events, threads = [], set()

    def progress(event):
        events.append(event)
        threads.add(threading.current_thread())
        if len(events) == 12:
            archive.gate.set()

    run(SWINGING, progress=progress)
    assert len(events) >= 12
    assert threads == {threading.current_thread()}
    assert events[-1].stage == "done"


def test_raising_in_progress_cancels_without_waiting(archive, monkeypatch):
    monkeypatch.setattr(gaia, "HEARTBEAT", 0.02)
    archive.gate.clear()
    count = 0

    def progress(_event):
        nonlocal count
        count += 1
        if count == 12:
            raise KeyboardInterrupt

    start = time.monotonic()
    with pytest.raises(KeyboardInterrupt):
        run(SWINGING, progress=progress)
    assert time.monotonic() - start < 5


def test_a_star_that_takes_too_long_is_an_error(archive, monkeypatch):
    monkeypatch.setattr(gaia, "HEARTBEAT", 0.02)
    monkeypatch.setattr(gaia, "STAR_TIME_LIMIT", 0.5)
    archive.gate.clear()
    with pytest.raises(ArchiveError, match="too long"):
        run(SWINGING)


def test_requests_carry_only_a_generic_client_name(archive):
    run(SWINGING)
    sent = "\n".join(archive.sent).lower()
    assert "user-agent: python-client" in sent
    assert "lesath" not in sent
    assert "from:" not in sent
