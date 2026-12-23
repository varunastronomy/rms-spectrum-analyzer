<!-- PORTFOLIO_VISUAL_START -->
<p align="center">
  <img src="assets/portfolio-header.gif" width="960" alt="RMS Spectrum Analyzer · Measure power spectra and energy-resolved fractional RMS.">
</p>
<!-- PORTFOLIO_VISUAL_END -->

# RMS Spectrum Analyzer

[Synthetic RMS Spectrum Analyzer cover](assets/rms-spectrum-analyzer-banner.png)

### Energy-resolved X-ray variability with Stingray

[![Quality checks](https://github.com/varunastronomy/rms-spectrum-analyzer/actions/workflows/quality-checks.yml/badge.svg)](https://github.com/varunastronomy/rms-spectrum-analyzer/actions/workflows/quality-checks.yml)
[![Python](https://img.shields.io/badge/Python-3.10%2B-177E78?logo=python&logoColor=white)](https://www.python.org/)
[![Stingray](https://img.shields.io/badge/Timing-Stingray-177E78)](https://docs.stingray.science/)

RMS Spectrum Analyzer measures frequency-integrated fractional variability from FITS event lists across one or more energy bands. It respects GTIs, creates fractional-rms-normalized averaged power spectra, processes observations concurrently, checkpoints progress, and exports compact observation-by-observation RMS tables.

> **Scientific boundary:** an RMS value depends on energy selection, GTIs, time resolution, segment size, frequency interval, background, Poisson-noise treatment, gaps, dead time, and normalization. The program automates a calculation; it does not certify those choices.

## Copyright, permission, and mandatory citation

> **COPYRIGHT © 2026 M. VARUN, CHRIST (DEEMED TO BE UNIVERSITY), BENGALURU (BANGALORE), INDIA. ALL RIGHTS RESERVED.**
>
> **NO PERMISSION IS GRANTED TO USE, COPY, MODIFY, REDISTRIBUTE, REPUBLISH, OR INCORPORATE THIS SOFTWARE INTO ANOTHER PROJECT WITHOUT PRIOR WRITTEN PERMISSION FROM THE AUTHOR. WHEN PERMISSION IS GRANTED, CLEAR ATTRIBUTION AND CITATION OF M. VARUN AND THIS REPOSITORY ARE MANDATORY.**

## Workflow

```mermaid
flowchart LR
    A[Event-file list] --> B[Read TIME, PI, GTI, MJDREF]
    B --> C[Select ObsIDs and energy bands]
    C --> D[GTI-aware event lists]
    D --> E[Light curves]
    E --> F[Fractional-rms averaged PDS]
    F --> G[Integrate selected frequency interval]
    G --> H[RMS and uncertainty]
    H --> I[Checkpoint and final CSVs]
```

<p align="center"><img src="assets/rms-spectrum-workflow.gif" alt="Synthetic RMS Spectrum Analyzer workflow animation" width="900"></p>

The cover and animation are explicitly synthetic illustrations, not observational timing results.

## Capabilities

- Reads relative or absolute event paths from a list file.
- Selects all or specified ObsIDs interactively.
- Supports one or multiple energy ranges and converts keV bands to PI channels using the script's 100-channel-per-keV convention.
- Preserves GTIs and MJD reference values in Stingray event objects.
- Checks the longest continuous GTI against the requested PDS segment size.
- Builds averaged power spectra with `norm="frac"`.
- Integrates RMS and its uncertainty over the requested usable frequency interval.
- Saves light-curve and PDS quicklooks for every successful observation/band pair.
- Uses four worker processes with one-at-a-time recovery after a broken process pool.
- Checkpoints after completed observations and resumes without repeating complete band sets.
- Produces final tables with zero-RMS values retained and a companion view with zero/invalid RMS cells blanked.

## Run

```bash
python rms_spectrum_analyzer.py
```

The program asks for the event-list path, observations, time bin, segment size, frequency range, and energy bands.

Example event list:

```text
/data/1050000001/xti/event_cl/ni1050000001_0mpu7_cl.evt
/data/1050000002/xti/event_cl/ni1050000002_0mpu7_cl.evt
```

## Outputs

Each event directory receives an `RMS/` folder with light-curve and power-spectrum PNGs. The list-file directory receives a checkpoint table plus `Final_RMS_<segment>_zeros.csv` and `Final_RMS_<segment>_no_zeros.csv`.

## Scientific notes

- The lowest independent Fourier frequency is set by the segment length; the usable upper frequency cannot exceed the Nyquist frequency from the time bin.
- Energy-to-PI conversion is instrument-specific. Verify the assumed relationship before using the script with another detector or calibration convention.
- Fractional-rms power and `compute_rms` inherit Stingray's normalization and noise-handling behavior for the installed version.
- The current code does not apply an explicit background dilution correction to the source fractional RMS.
- A zero result may represent noise subtraction or insufficient sensitivity; it is not automatically evidence of no intrinsic variability.
- Quicklook plots require scientific inspection and are not validated merely because files were created.

## Validation boundary

The repository passed static parsing, import-independent compilation, and output-structure inspection. A lightweight synthetic test exercises the documentation animation only; no claim of recovered astrophysical RMS is made. Real event processing and scientific validation were not performed for publication.

## Citation and author

See [`CITATION.cff`](CITATION.cff). Citation does not replace written permission.

**M. Varun**<br>X-ray astronomy researcher and scientific Python developer<br>CHRIST (Deemed to be University), Bengaluru, India<br>[GitHub: varunastronomy](https://github.com/varunastronomy)
