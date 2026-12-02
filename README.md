[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000577-blue)](https://doi.org/10.82901/nemar.nm000577)

# Differentiating filter-induced oscillations from physiological stimulation-evoked potentials in intracranial recordings

18 patients, 26 recordings (0.45 h) at 10 kHz, one channel each, from the globus pallidus internus (`acq-gpi`,
patients p11-p18), subthalamic nucleus (`acq-stn`, p1-p5) and a white-matter tract target (`acq-wmt`, p6-p10), released as single-column
CSV files `<loc>/p<patient>_s<site>_<loc>.csv` (column `Values`, "voltage readouts only"; sampling rate 10 kHz per the Zenodo description).
Subjects keep the release patient numbers (`sub-pNN`), the site number is the run.

Values are written unscaled (unit V as released; the amplifier gain is not stated and readouts clip at +-5). Stimulation trains are visible as
artifacts; the authors' detection code (figure*_analysis.py) is kept in `sourcedata/zenodo-22805379/`. Not in the release: electrode type and
coordinates, reference, filters, stimulation parameters per file, participant age/sex, line frequency.

## Units correction (2026-10)

The STN channel was labelled `V` in channels.tsv (the release calls the column "voltage readouts"). Read as volts, the median channel standard deviation is about 0.6 V and the readouts clip at +-5. That is the input range of an acquisition device, not a tissue potential: subthalamic LFPs are in the microvolt range. The amplifier gain is not stated in the release, so the true scale cannot be derived. The channel is now labelled `n/a` in channels.tsv. The stored values are unchanged, and relative amplitudes within a recording are unaffected.

The release files state no unit: each CSV has the single column header `Values`, and no axis label, comment or string
in the authors' scripts in `sourcedata/` gives an amplitude unit. "unit V as released" above means the stored numbers,
not a stated unit.
All 26 `.vhdr` headers were updated in version 1.0.1 to declare `n/a` (matching `channels.tsv` and `code/c1014s7_conv_g13.py`), so MNE reads the stored values with scale 1. Receipt: `code/receipts/2026-10-29_vhdr-units-na.md`.

## Review notes (Oct 2026, fix-all follow-up)

- BrainVision headers (Oct 2026): the 26 `.vhdr` headers still gave the converter's default unit (V / uV) after channels.tsv
  `units` was set to n/a; their unit fields now repeat channels.tsv (26 channel lines set to n/a; data unchanged). The headers
  are plain git text files (the deposited header, verified against its annex key, with only the unit fields changed).

## Ethics

University Health Network Research Ethics Board; written informed consent from all participants (Zivkovic et al. 2026, Neuromodulation, doi:10.1016/j.neurom.2026.10.005).

## Citation and contact

Luka Zivkovic, Luka Milosevic. "Differentiating filter-induced oscillations from physiological stimulation-evoked potentials in intracranial recordings". Zenodo, https://doi.org/10.5281/zenodo.22805379 (CC-BY-4.0); related publication: https://doi.org/10.1016/j.neurom.2026.10.005. This deposit is a signal-identical BIDS conversion of that release.

## Conversion

- Converted from Zenodo record 22805379 (`sourcedata/zenodo-22805379/`) via `code/c1014s7_conv_g13.py`: each single-column CSV (`Values` at 10 kHz) is written unscaled as one BrainVision float32 iEEG run (`sub-pNN/ieeg/`), with channel units set to `n/a` in both `.vhdr` headers and `_channels.tsv`.

## Licence and ethics status (2026-12-02)

- Licence recorded for this deposit: CC-BY-4.0, matching Zenodo record 10.5281/zenodo.22805379 (CC-BY-4.0).
- Ethics approvals recorded in dataset_description.json: University Health Network Research Ethics Board; written informed consent from all participants (Zivkovic et al. 2026, Neuromodulation, doi:10.1016/j.neurom.2026.10.005).

## At a glance

- 18 participant(s); 26 BrainVision iEEG recording(s); task(s): stim; sampling 10000 Hz (conversion is signal-identical; details in Conversion above).
