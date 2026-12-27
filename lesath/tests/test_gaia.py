import json
import math
import threading
import time

import pandas as pd
import pytest

from lesath import gaia
from lesath.api import Answer, ArchiveError, Candidate, check_star
from lesath.tests.fake_archive import FLAGS, HERE, FakeArchive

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


def orbits_of(source_id):
    header, *rows = (HERE / "orbits.csv").read_text().splitlines(keepends=True)
    return header + "".join(r for r in rows if r.startswith(str(source_id)))


def archive_field(archive, tic_id=SWINGING):
    x = pd.read_csv(HERE / "candidates.csv").set_index("star").loc[f"TIC{tic_id}"]
    return archive.table_query(f"gaia_source CIRCLE({x.ra},{x.dec},{gaia.FIELD_ARCSEC / 3600})")[1]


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
        "field": archive_field(archive),
        "orbits": orbits_of(5505717481529404416),
        "velocities": (HERE / "velocities/5505717481529404416.csv").read_text(),
    }[kind]
    if normal is None:
        x = pd.read_csv(HERE / "candidates.csv").set_index("star").loc[f"TIC{SWINGING}"]
        row = {"ID": SWINGING, "RA_orig": x.ra, "Dec_orig": x.dec, "Tmag": x.st_tmag}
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


VELOCITY_HEADER = (HERE / "velocities/5505717481529404416.csv").read_text().splitlines()[0] + "\n"
SWINGING_ID = 5505717481529404416


def flags(target, neighbours="{0},true,true,"):
    """What the flag table holds when every neighbour has the same flags. {0} is the star's id."""
    rows = {str(SWINGING_ID): target}
    return lambda ids: FLAGS + "".join(f"{i},{rows.get(i, neighbours).format(i)}\n" for i in ids)


@pytest.mark.parametrize("empty", ["", " \n", VELOCITY_HEADER], ids=["nothing", "space", "header"])
@pytest.mark.parametrize("kind", ["velocities", "brightness"])
def test_an_empty_file_that_gaia_says_it_has_is_an_error(archive, tmp_path, kind, empty):
    archive.replies[kind] = [(200, empty)]
    with pytest.raises(ArchiveError):
        run(SWINGING, cache_dir=tmp_path)
    archive.replies.clear()
    assert run(SWINGING, cache_dir=tmp_path).candidates[0].answer is Answer.WARNING


@pytest.mark.parametrize(
    "target",
    ["{0},false,true,0.0", ",,,", "{0},true,true,1.0"],
    ids=["no velocities", "not in the flag table", "only double-lined visits"],
)
def test_velocities_gaia_does_not_have_are_not_downloaded(archive, target):
    archive.flags = flags(target)
    r = run(SWINGING).candidates[0]
    assert archive.count("velocities") == 0
    assert r.swing.answer is Answer.NOT_ENOUGH_DATA
    assert "no speeds" in r.swing.reason


@pytest.mark.parametrize("neighbour", ["{0},true,false,", ",,,"])
def test_brightness_gaia_does_not_have_is_not_downloaded(archive, neighbour):
    archive.flags = flags("{0},true,true,0.0", neighbour)
    r = run(SWINGING).candidates[0]
    assert archive.count("brightness") == 0
    assert r.neighbour.answer is Answer.NOT_ENOUGH_DATA


@pytest.mark.parametrize(
    "bad",
    [
        FLAGS,
        FLAGS + f"{SWINGING_ID},{SWINGING_ID},true,true,0.0\n",
        FLAGS + "1111111111111111111,1111111111111111111,true,true,0.0\n",
        "",
    ],
    ids=["no rows", "a star missing", "another star", "nothing"],
)
def test_incomplete_flags_are_an_error_new_and_saved(archive, tmp_path, bad):
    want = run(SWINGING, cache_dir=tmp_path)
    (saved,) = saved_files(tmp_path, "flags")
    saved.write_text(bad)
    archive.replies["flags"] = [(200, bad)]
    with pytest.raises(ArchiveError):
        run(SWINGING, cache_dir=tmp_path)
    archive.replies.clear()
    assert run(SWINGING, cache_dir=tmp_path) == want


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
    archive.tables["field"] = f"{HEADER}\n{row}\n"
    r = run(SWINGING).candidates[0]
    assert archive.count("velocities") == archive.count("brightness") == 0
    assert "too faint" in r.swing.reason
    assert r.neighbour.answer is Answer.NOTHING_FOUND


def test_two_possible_targets_end_the_search(archive):
    x = pd.read_csv(HERE / "candidates.csv").set_index("star").loc[f"TIC{SWINGING}"]
    rows = [field_row(i, x.ra, x.dec, x.st_tmag + 0.5, 10.0) for i in (5, 6)]
    archive.tables["field"] = "\n".join([HEADER, *rows]) + "\n"
    r = run(SWINGING)
    assert r.candidates[0].answer is Answer.NOT_ENOUGH_DATA
    assert "two Gaia stars" in r.candidates[0].orbit.reason
    assert set(archive.requests) == {"tic", "field", "count"}


@pytest.mark.parametrize(
    "rows",
    [[], [{"ID": SWINGING, "RA_orig": 1.0, "Dec_orig": 1.0, "Tmag": None}]],
    ids=["unknown", "no Tmag"],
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


# Damaged files. Each kind below hides or invents a warning if it is believed.

ORBIT_ONLY = 237200747
SWING_ONLY = 239638934


def one_time_missing(text):
    header, first, *rest = text.splitlines(keepends=True)
    cells = first.split(",")
    cells[header.split(",").index("obs_time_rv")] = ""
    return "".join([header, ",".join(cells), *rest])


def another_star(text):
    header, *rows = text.splitlines(keepends=True)
    return header + "".join("1111111111111111111" + r[19:] for r in rows)


def only_target(text):
    header, *rows = text.splitlines(keepends=True)
    targets = {str(w["source_id"]) for w in json.loads((HERE / "expected.json").read_text())}
    return header + "".join(r for r in rows if r.split(",")[0] in targets)


DAMAGE = {
    "orbit row cut off": (ORBIT_ONLY, "orbits", lambda t: t[: t.rindex(",")]),
    "orbit missing": (ORBIT_ONLY, "orbits", lambda t: t.splitlines(keepends=True)[0]),
    "orbit of another star": (ORBIT_ONLY, "orbits", another_star),
    "field with only the target": (CULPRIT, "field", only_target),
    "field cut off": (CULPRIT, "field", lambda t: t[: len(t) // 2]),
    "velocity time missing": (SWING_ONLY, "velocities", one_time_missing),
    "velocities cut off": (SWING_ONLY, "velocities", lambda t: t[: len(t) // 2]),
    "velocities of another star": (SWING_ONLY, "velocities", another_star),
    "brightness cut off": (CULPRIT, "brightness", lambda t: t[: len(t) // 2]),
    "brightness of another star": (CULPRIT, "brightness", another_star),
}
damaged = pytest.mark.parametrize("tic_id, kind, damage", DAMAGE.values(), ids=DAMAGE)


def saved_files(folder, kind):
    return [p for p in folder.rglob("*.csv") if p.relative_to(folder).parts[1].startswith(kind)]


@damaged
def test_a_damaged_reply_is_asked_again(archive, tmp_path, tic_id, kind, damage):
    want = run(tic_id, cache_dir=tmp_path)
    good = saved_files(tmp_path, kind)[0]
    archive.replies[kind] = [(200, damage(good.read_text()))]
    with pytest.raises(ArchiveError):
        run(tic_id)
    archive.replies.clear()
    assert run(tic_id) == want


@damaged
def test_a_damaged_saved_file_is_fetched_again(archive, tmp_path, tic_id, kind, damage):
    want = run(tic_id, cache_dir=tmp_path)
    good = {p: p.read_text() for p in saved_files(tmp_path, kind)}
    for p, text in good.items():
        p.write_text(damage(text))
    archive.replies[kind] = [(503, "")]
    with pytest.raises(ArchiveError):
        run(tic_id, cache_dir=tmp_path)
    archive.replies.clear()
    assert run(tic_id, cache_dir=tmp_path) == want
    assert {p: p.read_text() for p in good} == good


def test_a_saved_file_that_is_not_text_is_fetched_again(archive, tmp_path):
    want = run(SWING_ONLY, cache_dir=tmp_path)
    for p in tmp_path.rglob("*.*"):
        p.write_bytes(b"\xff\xfe\x00")
    assert run(SWING_ONLY, cache_dir=tmp_path) == want


def test_saved_tables_without_a_count_are_counted_and_kept(archive, tmp_path):
    want = run(CULPRIT, cache_dir=tmp_path)
    counts = list(tmp_path.rglob("*.count"))
    assert len(counts) == 2
    for p in counts:
        p.unlink()
    archive.requests.clear()
    assert run(CULPRIT, cache_dir=tmp_path) == want
    assert archive.requests == ["count", "count"]


def test_a_tic_reply_about_another_star_is_an_error(archive):
    x = pd.read_csv(HERE / "candidates.csv").set_index("star").loc[f"TIC{SWINGING}"]
    row = {"ID": CULPRIT, "RA_orig": x.ra, "Dec_orig": x.dec, "Tmag": x.st_tmag}
    archive.replies["tic"] = [(200, json.dumps({"status": "COMPLETE", "data": [row]}))]
    with pytest.raises(ArchiveError):
        run(SWINGING)


@pytest.mark.parametrize("old", ["[1.0, 2.0, 3.0]", '{"ID": 5}', "[1.0,", "5"])
def test_an_old_or_damaged_saved_tic_reply_is_fetched_again(archive, tmp_path, old):
    want = run(SWINGING, cache_dir=tmp_path)
    (tmp_path / f"tic/{SWINGING}.json").write_text(old)
    assert run(SWINGING, cache_dir=tmp_path) == want
    assert archive.count("tic") == 2


# A star without its original position in the TIC


def tic_without_original_position(archive, **changes):
    """The swinging star with only its place in the year 2000, 23 arcsec from where Gaia saw it."""
    x = pd.read_csv(HERE / "candidates.csv").set_index("star").loc[f"TIC{SWINGING}"]
    dec = x.dec - 1.2 * 15.5 / 3600
    ra = x.ra + 0.9 * 15.5 / 3600 / math.cos(math.radians(dec))
    row = {"ID": SWINGING, "RA_orig": None, "Dec_orig": None, "Tmag": x.st_tmag}
    row |= {"ra": ra, "dec": dec, "pmRA": -900.0, "pmDEC": 1200.0} | changes
    archive.replies["tic"] = [(200, json.dumps({"status": "COMPLETE", "data": [row]}))]


def test_the_position_of_2000_is_moved_to_when_gaia_saw_the_star(archive):
    tic_without_original_position(archive)
    r = run(SWINGING)
    assert r.gaia_source_id == SWINGING_ID
    assert r.candidates[0].answer is Answer.WARNING


@pytest.mark.parametrize("unknown", ["pmRA", "pmDEC", "ra"])
def test_a_position_of_2000_with_unknown_drift_is_not_enough_data(archive, unknown):
    tic_without_original_position(archive, **{unknown: None})
    r = run(SWINGING)
    assert r.candidates[0].answer is Answer.NOT_ENOUGH_DATA
    assert "position" in r.candidates[0].orbit.reason
    assert archive.requests == ["tic"]


def test_a_saved_field_around_another_place_is_fetched_again(archive, tmp_path):
    """Such fields were saved when the position of 2000 was used as it is."""
    want = run(SWINGING, cache_dir=tmp_path)
    (saved,) = saved_files(tmp_path, "field")
    good = saved.read_text()
    header, *rows = good.splitlines(keepends=True)
    cells = rows[-1].split(",")
    dec = header.split(",").index("dec")
    cells[dec] = str(float(cells[dec]) + 100 / 3600)
    saved.write_text("".join([header, *rows[:-1], ",".join(cells)]))
    assert run(SWINGING, cache_dir=tmp_path) == want
    assert saved.read_text() == good


# Cases of the second review


def test_a_field_saved_around_a_slightly_different_position_is_not_used(archive, tmp_path):
    """2 arcsec off, the culprit leaves the field and another star enters: the count is the same."""
    want = run(CULPRIT)
    culprit = want.candidates[0].neighbour.numbers["gaia_source_id"]
    x = pd.read_csv(HERE / "candidates.csv").set_index("star").loc[f"TIC{CULPRIT}"]
    d = pd.read_csv(HERE / "field.csv", dtype=str).set_index("source_id")
    east = 1 / 3600 / math.cos(math.radians(x.dec))
    d.loc[culprit, ["ra", "dec"]] = [str(x.ra + 41.5 * east), str(x.dec)]
    other = d.loc[[culprit]].rename(index={culprit: "1111111111111111111"})
    other[["ra", "phot_g_mean_mag"]] = [str(x.ra - 43.8 * east), "20.5"]
    target = d.loc[[str(want.gaia_source_id), culprit]]
    archive.tables["field"] = pd.concat([target, other]).to_csv()
    assert run(CULPRIT).candidates[0].neighbour.answer is Answer.WARNING

    row = {"ID": CULPRIT, "RA_orig": x.ra - 2 * east, "Dec_orig": x.dec, "Tmag": x.st_tmag}
    archive.replies["tic"] = [(200, json.dumps({"status": "COMPLETE", "data": [row]}))]
    assert run(CULPRIT, cache_dir=tmp_path).candidates[0].neighbour.answer is Answer.NOTHING_FOUND
    archive.replies.clear()
    (tmp_path / f"tic/{CULPRIT}.json").unlink()
    # The name such files had before the position was part of it.
    for p in (tmp_path / f"gaia-dr4/field-{gaia.FIELD_ARCSEC}").iterdir():
        p.with_name(f"{CULPRIT}{p.suffix}").write_text(p.read_text())
    assert run(CULPRIT, cache_dir=tmp_path).candidates[0].neighbour.answer is Answer.WARNING


@pytest.mark.parametrize(
    "target",
    ["{0},,true,0.0", "{0},true,,0.0", "{0},,,", ",true,true,0.0", "7,true,true,0.0"],
    ids=["no velocity flag", "no brightness flag", "no flags", "flags without a row", "other row"],
)
def test_a_blank_flag_is_damage_and_not_a_no(archive, target):
    archive.flags = flags(target)
    with pytest.raises(ArchiveError):
        run(SWINGING)


def test_saved_flags_in_the_old_format_are_fetched_again(archive, tmp_path):
    want = run(SWINGING, cache_dir=tmp_path)
    (saved,) = saved_files(tmp_path, "flags")
    old = pd.read_csv(saved, dtype=str).drop(columns="flagged_id")
    saved.write_text(old.assign(has_epoch_rv="").to_csv(index=False))
    assert run(SWINGING, cache_dir=tmp_path) == want


def test_an_orbit_without_a_period_is_an_error(archive):
    text = archive.tables["orbits"] = (HERE / "orbits.csv").read_text()
    period = orbits_of(SWINGING_ID).splitlines()[-1].split(",")[2]
    assert period in text
    archive.tables["orbits"] = text.replace(period, "")
    with pytest.raises(ArchiveError):
        run(SWINGING)


GOOD_ROW = {"ID": SWINGING, "RA_orig": 111.7, "Dec_orig": -50.3, "Tmag": 10.6}


@pytest.mark.parametrize(
    "data",
    [
        [GOOD_ROW | {"RA_orig": float("nan")}],
        [GOOD_ROW | {"RA_orig": "east"}],
        [GOOD_ROW | {"Tmag": [10.6]}],
        [GOOD_ROW | {"Dec_orig": 123.0}],
        [GOOD_ROW | {"RA_orig": None, "ra": "x", "dec": 1.0, "pmRA": 1.0, "pmDEC": 1.0}],
        [{"ID": SWINGING}],
        [None],
        {"ID": SWINGING},
        None,
    ],
)
def test_a_malformed_tic_reply_is_an_error_and_not_saved(archive, tmp_path, data):
    archive.replies["tic"] = [(200, json.dumps({"status": "COMPLETE", "data": data}))]
    with pytest.raises(ArchiveError):
        run(SWINGING, cache_dir=tmp_path)
    assert archive.count("tic") == gaia.TRIES
    assert not (tmp_path / "tic").exists()


def test_a_star_that_drifts_over_the_pole_is_not_enough_data(archive):
    tic_without_original_position(archive, dec=89.9999)
    assert run(SWINGING).candidates[0].answer is Answer.NOT_ENOUGH_DATA
    assert archive.requests == ["tic"]
