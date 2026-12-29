"""Check the exported floating and fixed-support spectra. Requires NumPy 2."""
from pathlib import Path
import csv
import json
import numpy as np

root = Path(__file__).resolve().parent
def rows(name):
    with (root / name).open() as stream:
        return list(csv.DictReader(stream))

floating = rows("floating_rms.csv")
fixed = rows("thrust_rms.csv")
cases = rows("cases.csv")
assert len(cases) == 41 and len(floating) == 2850 and len(fixed) == 44
seeds = rows("seeds.csv")
assert len(seeds) == 6 * len(cases)
assert sum(c["status"] == "Retained" for c in cases) == 29
for case in cases:
    key = case["case_id"]
    raw = np.loadtxt(root / "data" / (key + ".csv"), delimiter=",", skiprows=1)
    f = raw[:, 0]
    np.testing.assert_allclose(f, np.arange(len(f)) / 600)
    a = raw[:, 1:].reshape(len(f), -1, 10)
    td = a[:, :, 4:]

    # Confirm that the offline viewer uses exactly the archived spectra.
    js = (root / "viewer" / (key + ".js")).read_text().strip().rstrip(";")
    assert js.startswith("show(") and js.endswith(")")
    meta, curves = json.loads("[" + js[5:-1] + "]")
    assert meta[0] == key and len(meta[1]) == a.shape[1]
    np.testing.assert_allclose(np.asarray(curves).transpose(2, 0, 1),
                               a[:, :, [0, 4, 5, 6, 7, 8, 9]], rtol=1e-11)
    assert len({v["wind_seed"] for v in seeds if v["case_id"] == key}) == 6
    for i, fn in enumerate([np.mean, np.min, np.max], 1):
        np.testing.assert_allclose(a[:, :, i], fn(td, axis=2), rtol=1e-12)
    if case["study"] == "Floating":
        subset = [r for r in floating if r["case_id"] == key]
        names = list(dict.fromkeys(r["channel"] for r in subset))
        assert len(names) == 19 and len(subset) == 95
        for r in subset:
            ix = (f >= float(r["lo"]) - 1e-10) & (f <= float(r["hi"]) + 1e-10)
            y = a[:, names.index(r["channel"]), :2]
            rms = np.sqrt(np.trapezoid(y[ix], f[ix], axis=0))
            np.testing.assert_allclose(rms, [float(r["FD"]), float(r["TD"])])
            share = rms[1]**2 / np.trapezoid(y[:, 1], f)
            np.testing.assert_allclose(share, float(r["TD_variance_share"]))
            assert int(r["included"]) == (case["status"] == "Retained" and share > .1)
            np.testing.assert_allclose(100*(rms[0]/rms[1]-1), float(r["error_pct"]), atol=1e-9)
    else:
        subset = [r for r in fixed if float(r["wind_m_s"]) == float(case["wind_m_s"])]
        assert len(subset) == 4
        masks = [(f >= float(r["bin_min_hz"])-1e-10) & (f <= float(r["bin_max_hz"])+1e-10) for r in subset]
        masks[1] &= ~(masks[2] | masks[3])
        for r, ix in zip(subset, masks):
            rms = np.sqrt(a[ix, 0, :2].sum(axis=0)/600)
            np.testing.assert_allclose(rms, [float(r["FD_RMS_MN"]), float(r["TD_RMS_MN"])])
            np.testing.assert_allclose(100*(rms[0]/rms[1]-1), float(r["error_pct"]), atol=1e-9)
for row in rows("floating_summary.csv"):
    e = np.array([float(r["error_pct"]) for r in floating if r["band"] == row["band"] and int(r["included"])])
    np.testing.assert_allclose([len(e),np.median(abs(e)),np.percentile(abs(e),90),sum(abs(e)<=20),np.median(e)],list(map(float,list(row.values())[1:])))
print("Verified 30 floating cases, 11 fixed cases and the screened statistics.")
