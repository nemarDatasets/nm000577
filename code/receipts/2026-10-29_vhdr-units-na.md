# Receipt: `.vhdr` unit V vs channels.tsv n/a; the release states no unit

**Claim**: the 26 `.vhdr` headers declare `V` while the 26 channels.tsv say `n/a`. The release files state no unit, so
the converter (`code/c1014s7_conv_g13.py`) writes `n/a` in both; the annexed headers keep `V` until regenerated.

**PR**: nemarDatasets/nm000577, data commit 0227af9e65270389549c9bae3b58946028af9d69 (this receipt is the next commit).

## Source

- NEMAR nm000577 `origin/main` 80bf6cfad7cef38cc576f2511b5eac63d6132503: all 26 `sub-pNN/ieeg/*_ieeg.{vhdr,eeg}` and
  `*_channels.tsv`. Each `.vhdr`/`.eeg` sha256 equals its git-annex key and each channels.tsv equals its git blob
  (column `vhdr+eeg+tsv == main`).
- Release: Zenodo 22805379 (doi:10.5281/zenodo.22805379, CC-BY-4.0), as copied in `sourcedata/zenodo-22805379/`:
  `data.zip` (26 CSVs) and the 12 `figure*_analysis.py` scripts. `data.zip` sha256
  `dcc91373548c59d2a2a11bcabe8a1cf8fd57779aa92711181ef0385ebd275519` equals its git-annex key at main and
  `sha256_original` in `DEIDENTIFICATION_MANIFEST.tsv`; each script equals its git blob and its manifest sha256.
  The Zenodo record description was not re-read for this receipt; the converter docstring and README at main quote it
  as "voltage readouts only" and for the 10 kHz rate, with no unit.
- Converter at main: `c1014s7_conv_g13.py` l. 29 passes `["V"]` to `write_run`, which writes it as the header unit
  (`b3w3_common.py` l. 45, `Ch1=<name>,,1.0,V`) and as the channels.tsv `units` (`b3w10_common.py` l. 31). The
  channels.tsv files at main say `n/a` (README "Units correction (2026-10)"), so converter, headers and tables disagree.
  At the PR head l. 29 passes `["n/a"]`, which gives `Ch1=<name>,,1.0,n/a` and `units` n/a, matching channels.tsv.
- Reader: MNE 1.13.2 `read_raw_brainvision` maps header unit `V` to scale 1 and FIFF unit V, and `n/a` to scale 1 and
  FIFF unit none (`mne/io/brainvision/brainvision.py`: `_unit_dict["n/a"] = 1`; units other than V/mV/µV/uV/nV are
  given `FIFF_UNIT_NONE`). The stored numbers come back unchanged either way; only the declared unit differs.

## Method

- Per recording: the `[Channel Infos]` entry of the `.vhdr`; the `units` of channels.tsv at main and at the head; the
  release CSV it came from (`<loc>/p<N>_s<site>_<loc>.csv`, by the converter's naming), its header line and sample
  count, and whether float32 of the CSV values equals the stored `.eeg` sample for sample; the FIFF unit MNE assigns
  and `get_data()` divided by the stored float32 numbers (non-zero samples).
- Authors' scripts: every match of `\b(µV|uV|mV|nV|volts?|voltages?|microvolts?|millivolts?)\b` or of a quoted or
  parenthesised `µV|uV|mV|nV|V` (case-insensitive), and every `set_ylabel` string.

## Result

| recording | release CSV | CSV header | samples | .vhdr channel (name, resolution, unit) | channels.tsv units main | channels.tsv head == main | vhdr+eeg+tsv == main | float32(CSV) == stored | MNE unit | MNE get_data / stored |
|---|---|---|---|---|---|---|---|---|---|---|
| sub-p01_task-stim_acq-stn_run-01 | stn/p1_s1_stn.csv | Values | 597040 | STN,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p02_task-stim_acq-stn_run-01 | stn/p2_s1_stn.csv | Values | 785239 | STN,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p02_task-stim_acq-stn_run-02 | stn/p2_s2_stn.csv | Values | 894875 | STN,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p03_task-stim_acq-stn_run-01 | stn/p3_s1_stn.csv | Values | 721434 | STN,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p04_task-stim_acq-stn_run-01 | stn/p4_s1_stn.csv | Values | 910544 | STN,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p04_task-stim_acq-stn_run-02 | stn/p4_s2_stn.csv | Values | 336548 | STN,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p05_task-stim_acq-stn_run-01 | stn/p5_s1_stn.csv | Values | 335478 | STN,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p06_task-stim_acq-wmt_run-01 | wmt/p6_s1_wmt.csv | Values | 335074 | WMT,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p07_task-stim_acq-wmt_run-01 | wmt/p7_s1_wmt.csv | Values | 337177 | WMT,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p08_task-stim_acq-wmt_run-01 | wmt/p8_s1_wmt.csv | Values | 336888 | WMT,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p08_task-stim_acq-wmt_run-02 | wmt/p8_s2_wmt.csv | Values | 125783 | WMT,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p09_task-stim_acq-wmt_run-01 | wmt/p9_s1_wmt.csv | Values | 337640 | WMT,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p10_task-stim_acq-wmt_run-01 | wmt/p10_s1_wmt.csv | Values | 337067 | WMT,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p11_task-stim_acq-gpi_run-01 | gpi/p11_s1_gpi.csv | Values | 1262277 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p12_task-stim_acq-gpi_run-01 | gpi/p12_s1_gpi.csv | Values | 1383354 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p12_task-stim_acq-gpi_run-02 | gpi/p12_s2_gpi.csv | Values | 156204 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p12_task-stim_acq-gpi_run-03 | gpi/p12_s3_gpi.csv | Values | 139164 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p12_task-stim_acq-gpi_run-04 | gpi/p12_s4_gpi.csv | Values | 1372896 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p13_task-stim_acq-gpi_run-01 | gpi/p13_s1_gpi.csv | Values | 1174287 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p13_task-stim_acq-gpi_run-02 | gpi/p13_s2_gpi.csv | Values | 1210707 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p14_task-stim_acq-gpi_run-01 | gpi/p14_s1_gpi.csv | Values | 830709 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p15_task-stim_acq-gpi_run-01 | gpi/p15_s1_gpi.csv | Values | 60000 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p16_task-stim_acq-gpi_run-01 | gpi/p16_s1_gpi.csv | Values | 645284 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p17_task-stim_acq-gpi_run-01 | gpi/p17_s1_gpi.csv | Values | 611581 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p18_task-stim_acq-gpi_run-01 | gpi/p18_s1_gpi.csv | Values | 600071 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |
| sub-p18_task-stim_acq-gpi_run-02 | gpi/p18_s2_gpi.csv | Values | 494821 | GPI,1.0,V | n/a | True | True | True | 107 (FIFF_UNIT_V) | 1.0 |

26 headers, 26 channel records, header units: V (26). CSV members in data.zip: 26. Every CSV has the single header
line `Values`.

| file | == main | sha256 == manifest | unit-like text (line: match) | set_ylabel strings |
|---|---|---|---|---|
| figure1_analysis.py | True | True | none | "Norm." |
| figure2_analysis.py | True | True | none | "Orders" |
| figure3_analysis.py | True | True | 95: voltages; 95: voltage; 110: voltages | 'AF', 'CF' |
| figure4_analysis.py | True | True | none | "frequency domain", "time domain" |
| figure5_analysis.py | True | True | none | "Method", "Normalized amp." |
| figureS1_S4_S7_analysis.py | True | True | none | "R2 values", f"Order = {o}" |
| figureS2_analysis.py | True | True | none | "Norm." |
| figureS3_analysis.py | True | True | none | "Orders" |
| figureS5_analysis.py | True | True | none | "Norm." |
| figureS6_analysis.py | True | True | none | "Orders" |
| figureS8_analysis.py | True | True | none | "Normalized amp." |
| figureS9_analysis.py | True | True | none | "Amplitude", "R2 statistic" |

The only unit-like words are "voltages"/"voltage" in two docstrings of `figure3_analysis.py` ("Normalizes voltages
according to maximum voltage across all ISIs within epoch.", "Normalizes voltages according to the variance of
background noise before each epoch."); neither gives a unit, and no amplitude axis label carries one.

**Coverage**: 26 of 26 recordings (headers, channels.tsv, `.eeg` against the release CSVs), 1 of 1 `data.zip`, 12 of
12 author scripts.

Reproduce: `python code/receipts/2026-10-29_vhdr-units-na.py <nm000577 root> <nm000577 git clone>` (Slurm job 14027514,
Python 3.12.15, MNE 1.13.2, numpy 2.5.4).
