"""src-generic-13 (Zenodo 22805379, CC BY 4.0, Zivkovic & Milosevic: 'Differentiating filter-induced oscillations from physiological
stimulation-evoked potentials in intracranial recordings') -> BIDS-iEEG.
Release data.zip: <loc>/p<patient>_s<site>_<loc>.csv, one column 'Values' (voltage readouts only), 10 kHz (Zenodo description);
loc in {gpi, stn, wmt}. Analysis scripts: stimulation trains (100 Hz etc.) detected from the stimulation artifacts in the same signal.
Usage: python c1014s7_conv_g13.py <record dir> <bids root>"""
import io, json, os, re, sys, zipfile
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c1014s7_common import add_electrodes_na, write_run, wtsv, wjson, finalize_common, src_copy, copy_code7, GEN

REC, OUT = sys.argv[1], sys.argv[2]
F = os.path.join(REC, "files")
FS = 10000.0
LOC = {"gpi": "globus pallidus internus (GPi)", "stn": "subthalamic nucleus (STN)", "wmt": "white matter tract target ('wmt' in the release file names)"}
z = zipfile.ZipFile(os.path.join(F, "data.zip"))
recs = []
for i in z.infolist():
    m = re.match(r"(gpi|stn|wmt)/p(\d+)_s(\d+)_(gpi|stn|wmt)\.csv$", i.filename)
    if m:
        recs.append((int(m[2]), int(m[3]), m[1], i))
recs.sort()
report, scans, subs = [], {}, {}
for pn, site, loc, info in recs:
    txt = z.read(info).decode()
    lines = txt.split()
    assert lines[0] == "Values", lines[0]
    x = np.array(lines[1:], dtype=np.float64)
    sub = f"sub-p{pn:02d}"; D = os.path.join(OUT, sub, "ieeg"); stem = f"{sub}_task-stim_acq-{loc}_run-{site:02d}"
    r = write_run(D, stem, x[:, None], FS, [f"{loc.upper()}"], ["n/a"], ["SEEG"], {
        "TaskName": "stim",
        "TaskDescription": "Intracranial recording during electrical stimulation trains, used to separate filter-induced oscillations from physiological stimulation-evoked potentials (Zenodo 22805379). Recording site: " + LOC[loc] + f", site {site} of patient p{pn} (release file name).",
        "Instructions": "n/a", "PowerLineFrequency": "n/a", "SoftwareFilters": "n/a", "HardwareFilters": "n/a",
        "iEEGReference": "n/a (not stated in the release)", "iEEGPlacementScheme": f"single intracranial recording site in/near the {LOC[loc]}",
        "ElectricalStimulation": True,
        "ElectricalStimulationParameters": "Stimulation trains (e.g. 100 Hz) are visible as artifacts in the signal; parameters are not listed in the release (see the analysis scripts in sourcedata)."},
        ch_extra=[{"description": f"release column 'Values' (voltage readout, unit as released; amplifier gain not stated; readouts clip at +-5) - {LOC[loc]}"}],
        comment=f"c1014s7_conv_g13.py: {info.filename} Values -> float32")
    r.update(file=info.filename, sub=sub, site=site, loc=loc)
    report.append(r)
    scans.setdefault(sub, []).append([f"ieeg/{stem}_ieeg.vhdr", "n/a"])
    subs.setdefault(sub, set()).add(loc)
    print(stem, json.dumps({k: r[k] for k in ("n_samples", "duration_s", "roundtrip_ok")}), flush=True)
for sub, rows in scans.items():
    wtsv(os.path.join(OUT, sub, f"{sub}_scans.tsv"), ["filename", "acq_time"], sorted(rows))
wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "age", "sex", "target"],
     [[s, "n/a", "n/a", ",".join(sorted(subs[s]))] for s in sorted(subs, key=lambda s: int(s[5:]))])
wjson(os.path.join(OUT, "participants.json"), {"age": {"Description": "not in the release"}, "sex": {"Description": "not in the release"},
                                                "target": {"Description": "recording target(s) from the release folder/file names (gpi, stn, wmt)"}})
add_electrodes_na(OUT, "No electrode coordinates are released; the recording target (GPi, STN or white-matter tract) is given by the acq entity / file name. x/y/z n/a.")
src_copy([(os.path.join(F, fn), fn) for fn in sorted(os.listdir(F))], os.path.join(OUT, "sourcedata", "zenodo-22805379"))
copy_code7(OUT, __file__)
hrs = sum(r["duration_s"] for r in report) / 3600
finalize_common(OUT, name="Differentiating filter-induced oscillations from physiological stimulation-evoked potentials in intracranial recordings (Zenodo 22805379)",
    dtype="raw", license_="CC-BY-4.0", authors=["Luka Zivkovic", "Luka Milosevic"], refs=["https://doi.org/10.5281/zenodo.22805379"],
    howto="Cite Zivkovic, L. & Milosevic, L. Differentiating filter-induced oscillations from physiological stimulation-evoked potentials in intracranial recordings. Zenodo, https://doi.org/10.5281/zenodo.22805379",
    keywords=["deep brain stimulation", "evoked potentials", "globus pallidus internus", "subthalamic nucleus", "stimulation artifact", "filtering"],
    source=[{"URL": "https://doi.org/10.5281/zenodo.22805379", "DOI": "10.5281/zenodo.22805379", "Version": "Zenodo record 22805379 (files as downloaded 2026-10-11, md5 verified)"}],
    generated_by=GEN("c1014s7_conv_g13.py", "Each release CSV (one 'Values' column at 10 kHz) written as one BrainVision float32 run, unscaled."),
    readme=f"""# Stimulation-evoked potentials vs filter-induced oscillations (Zenodo 22805379)

{len(subs)} patients, {len(report)} recordings ({hrs:.2f} h) at 10 kHz, one channel each, from the globus pallidus internus (`acq-gpi`,
patients p11-p18), subthalamic nucleus (`acq-stn`, p1-p5) and a white-matter tract target (`acq-wmt`, p6-p10), released as single-column
CSV files `<loc>/p<patient>_s<site>_<loc>.csv` (column `Values`, "voltage readouts only"; sampling rate 10 kHz per the Zenodo description).
Subjects keep the release patient numbers (`sub-pNN`), the site number is the run.

Values are written unscaled (unit n/a: the release states no unit; the amplifier gain is not stated and readouts clip at +-5). Stimulation trains are visible as
artifacts; the authors' detection code (figure*_analysis.py) is kept in `sourcedata/zenodo-22805379/`. Not in the release: electrode type and
coordinates, reference, filters, stimulation parameters per file, participant age/sex, line frequency.
""", changes_note="BIDS conversion of Zenodo 22805379 for NEMAR (convert_20261014 slice 7).")
json.dump({"recordings": report}, open(os.path.join(OUT, "code", "conversion_report.json"), "w"), indent=1, default=str)
print(json.dumps({"recordings": len(report), "subjects": len(subs), "hours": hrs, "rt_all": all(r["roundtrip_ok"] for r in report)}))
print("CONVERT_DONE")
