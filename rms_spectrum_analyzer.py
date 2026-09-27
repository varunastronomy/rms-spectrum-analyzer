#!/usr/bin/env python3

from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
import glob
import os
import readline
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import stingray
from astropy.io import fits
from stingray import AveragedPowerspectrum, EventList


def path_completer(text, state):
    text = os.path.expanduser(text)
    matches = glob.glob(text + "*")
    matches = [match + "/" if os.path.isdir(match) else match for match in matches]
    try:
        return matches[state]
    except IndexError:
        return None


def list_completer(values):
    def complete(text, state):
        current = text.split(",")[-1].strip()
        matches = [value for value in values if value.startswith(current)]
        try:
            return matches[state]
        except IndexError:
            return None

    return complete


def use_path_completion():
    readline.set_completer(path_completer)
    readline.parse_and_bind("tab: complete")


def use_list_completion(values):
    readline.set_completer(list_completer(values))
    readline.parse_and_bind("tab: complete")


def ask_text(prompt, default):
    value = input(f"{prompt} [{default}]: ").strip()
    if value == "":
        return default
    return value


def ask_float(prompt, default):
    value = input(f"{prompt} [{default}]: ").strip()
    if value == "":
        return float(default)
    return float(value)


def ask_int(prompt, default):
    value = input(f"{prompt} [{default}]: ").strip()
    if value == "":
        return int(default)
    return int(value)


def ask_yes_no(prompt, default="yes"):
    default = default.lower()
    while True:
        value = ask_text(prompt, default).lower()
        if value in ["yes", "y"]:
            return True
        if value in ["no", "n"]:
            return False
        print("Please enter yes or no")


def parse_energy_range(text):
    parts = text.replace("-", ":").split(":")
    low = float(parts[0].strip())
    high = float(parts[1].strip())
    pi_min = int(round(low * 100))
    pi_max = int(round(high * 100))
    label = f"{low:.1f}_{high:.1f}keV"
    return {"emin": low, "emax": high, "pi_min": pi_min, "pi_max": pi_max, "label": label}


def ask_energy_ranges():
    multiple = ask_text("Multiple energy ranges? yes or no", "no").lower()

    if multiple in ["yes", "y"]:
        value = ask_text("Enter energy ranges in keV", "0.6:8.0, 0.6:3.0, 3.0:8.0")
        ranges = []
        for item in value.split(","):
            item = item.strip()
            if item != "":
                ranges.append(parse_energy_range(item))
        return ranges

    value = ask_text("Enter energy range in keV", "0.6:8.0")
    return [parse_energy_range(value)]


def read_event_list(event_list_file):
    event_files = []
    for line in event_list_file.read_text().splitlines():
        line = line.strip()
        if line == "":
            continue
        path = Path(os.path.expanduser(line))
        if not path.is_absolute():
            path = event_list_file.parent / path
        event_files.append(path)
    return event_files


def get_obsid(event_file):
    name = event_file.name
    if name.startswith("ni"):
        return name.split("_")[0].replace("ni", "")
    return event_file.parent.parent.name


def read_event_data(event_file):
    with fits.open(event_file, memmap=True) as hdul:
        time = np.asarray(hdul["EVENTS"].data["TIME"], dtype=float)
        pi = np.asarray(hdul["EVENTS"].data["PI"], dtype=int)
        start = np.asarray(hdul["GTI"].data["START"], dtype=float)
        stop = np.asarray(hdul["GTI"].data["STOP"], dtype=float)
        gti = np.column_stack([start, stop])
        header = hdul["EVENTS"].header
        mjdref = float(header.get("MJDREFI", 0.0)) + float(header.get("MJDREFF", 0.0))
    return time, pi, gti, mjdref


def exposure_from_gti(gti):
    return float(np.sum(gti[:, 1] - gti[:, 0]))


def longest_segment_from_gti(gti):
    return float(np.max(gti[:, 1] - gti[:, 0]))


def read_longest_segment(event_file):
    with fits.open(event_file, memmap=True) as hdul:
        start = np.asarray(hdul["GTI"].data["START"], dtype=float)
        stop = np.asarray(hdul["GTI"].data["STOP"], dtype=float)
        gti = np.column_stack([start, stop])
    return longest_segment_from_gti(gti)


def choose_event_files(event_files):
    obsids = [get_obsid(path) for path in event_files]
    print("Available ObsIDs:")
    for obsid in obsids:
        print(obsid)

    use_list_completion(obsids + ["all"])
    choice = ask_text("Use all observations or enter ObsIDs separated by comma", "all")

    if choice.lower() == "all":
        return event_files

    wanted = []
    for item in choice.replace(",", " ").split():
        item = item.strip()
        if item != "":
            wanted.append(item)

    selected = []
    for event_file, obsid in zip(event_files, obsids):
        if obsid in wanted:
            selected.append(event_file)

    return selected


def make_event_list(time, pi, gti, mjdref, pi_min, pi_max):
    selected = (pi >= pi_min) & (pi < pi_max)
    selected_time = np.sort(time[selected])
    events = EventList(time=selected_time, gti=gti, mjdref=mjdref, skip_checks=True)
    return events, selected_time


def make_lightcurve(events, dt):
    return events.to_lc(dt=dt)


def make_pds(lightcurve, segment_size):
    try:
        return AveragedPowerspectrum.from_lightcurve(
            lightcurve,
            segment_size=segment_size,
            norm="frac",
            silent=True,
        )
    except AttributeError:
        return AveragedPowerspectrum(
            lightcurve,
            segment_size=segment_size,
            norm="frac",
        )


def save_lightcurve_plot(lightcurve, output_png, dt):
    plt.figure(figsize=(8, 4))
    plt.plot(lightcurve.time, lightcurve.counts / dt, color="black", lw=0.8)
    plt.xlabel("Time (s)")
    plt.ylabel("Rate")
    plt.tight_layout()
    plt.savefig(output_png, dpi=200)
    plt.close()


def save_pds_plot(power_spectrum, output_png):
    positive = (power_spectrum.freq > 0) & np.isfinite(power_spectrum.power)
    plt.figure(figsize=(7, 5))
    plt.loglog(power_spectrum.freq[positive], power_spectrum.power[positive], color="black")
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Power")
    plt.tight_layout()
    plt.savefig(output_png, dpi=200)
    plt.close()


def calculate_rms(power_spectrum, freq_min, freq_max):
    good = (power_spectrum.freq > 0) & np.isfinite(power_spectrum.power)
    frequencies = power_spectrum.freq[good]
    powers = power_spectrum.power[good]
    lowest_frequency = float(np.min(frequencies))
    highest_frequency = float(np.max(frequencies))
    lower_frequency = max(freq_min, lowest_frequency)
    upper_frequency = min(freq_max, highest_frequency)
    selected = (frequencies >= lower_frequency) & (frequencies <= upper_frequency)

    if upper_frequency <= lower_frequency or int(np.sum(selected)) == 0:
        return "", "", lower_frequency, upper_frequency, 0, "", ""

    rms, rms_error = power_spectrum.compute_rms(lower_frequency, upper_frequency)
    return (
        float(rms),
        float(rms_error),
        lower_frequency,
        upper_frequency,
        int(np.sum(selected)),
        float(np.nanmedian(powers[selected])),
        float(np.nanmax(powers[selected])),
    )


def save_final_csv(rows, output_file, energy_ranges, remove_zero_rms=False):
    table = pd.DataFrame(rows)
    if table.empty:
        return
    obsids = list(dict.fromkeys(table["obsid"]))
    parameters = ["segment_size", "rms", "rms_error"]

    final_rows = []
    for energy_range in energy_ranges:
        band = energy_range["label"]
        band_table = table[table["band"] == band]
        for parameter in parameters:
            row = {"Parameter": f"{parameter}_{band}"}
            for obsid in obsids:
                match = band_table[band_table["obsid"] == obsid]
                if len(match) == 0:
                    row[obsid] = ""
                    continue
                value = match[parameter].iloc[0]
                if remove_zero_rms and parameter in ["rms", "rms_error"]:
                    numeric_value = pd.to_numeric(pd.Series([value]), errors="coerce").iloc[0]
                    if pd.isna(numeric_value) or numeric_value == 0:
                        value = ""
                row[obsid] = value
            final_rows.append(row)

    pd.DataFrame(final_rows).to_csv(output_file, index=False)


def load_checkpoint_rows(checkpoint_csv, final_csv, energy_ranges):
    if checkpoint_csv.exists():
        table = pd.read_csv(checkpoint_csv, dtype={"obsid": str})
        return table.to_dict("records")

    if not final_csv.exists():
        return []

    table = pd.read_csv(final_csv, dtype=str)
    rows = []
    for obsid in table.columns:
        if obsid == "Parameter":
            continue
        for energy_range in energy_ranges:
            band = energy_range["label"]
            row = {
                "obsid": obsid,
                "event_file": "",
                "band": band,
                "pi_min": energy_range["pi_min"],
                "pi_max": energy_range["pi_max"],
                "dt": "",
                "segment_size": "",
                "freq_min": "",
                "freq_max": "",
                "actual_freq_min": "",
                "actual_freq_max": "",
                "exposure": "",
                "longest_segment": "",
                "counts": "",
                "count_rate": "",
                "segments": "",
                "rms": "",
                "rms_error": "",
            }
            for parameter in ["segment_size", "rms", "rms_error"]:
                match = table[table["Parameter"] == f"{parameter}_{band}"]
                if len(match) > 0:
                    row[parameter] = match[obsid].iloc[0]
            rows.append(row)
    return rows


def completed_obsids(rows, energy_ranges):
    required_bands = {energy_range["label"] for energy_range in energy_ranges}
    by_obsid = {}
    for row in rows:
        obsid = str(row.get("obsid", ""))
        band = row.get("band", "")
        if obsid and band:
            by_obsid.setdefault(obsid, set()).add(band)
    return {obsid for obsid, bands in by_obsid.items() if required_bands.issubset(bands)}


def save_checkpoint(rows, checkpoint_csv):
    pd.DataFrame(rows).to_csv(checkpoint_csv, index=False)


def process_event_file(task):
    event_file, dt, segment_size, freq_min, freq_max, energy_ranges = task
    event_file = Path(event_file)
    obsid = get_obsid(event_file)
    time, pi, gti, mjdref = read_event_data(event_file)
    exposure = exposure_from_gti(gti)
    longest_segment = longest_segment_from_gti(gti)
    output_root = event_file.parent / "RMS"
    output_root.mkdir(parents=True, exist_ok=True)

    rows = []
    messages = []
    for energy_range in energy_ranges:
        band = energy_range["label"]
        pi_min = energy_range["pi_min"]
        pi_max = energy_range["pi_max"]

        row = {
            "obsid": obsid,
            "event_file": str(event_file),
            "band": band,
            "pi_min": pi_min,
            "pi_max": pi_max,
            "dt": dt,
            "segment_size": segment_size,
            "freq_min": freq_min,
            "freq_max": freq_max,
            "actual_freq_min": 1.0 / segment_size,
            "actual_freq_max": "",
            "exposure": exposure,
            "longest_segment": longest_segment,
            "counts": "",
            "count_rate": "",
            "segments": "",
            "rms": "",
            "rms_error": "",
        }

        if longest_segment < segment_size:
            messages.append(f"{obsid} {band} skipped: longest segment = {longest_segment} seconds")
            rows.append(row)
            continue

        events, selected_time = make_event_list(time, pi, gti, mjdref, pi_min, pi_max)
        row["counts"] = int(len(selected_time))
        row["count_rate"] = float(len(selected_time) / exposure) if exposure > 0 else ""

        if len(selected_time) == 0:
            messages.append(f"{obsid} {band} skipped")
            rows.append(row)
            continue

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                lightcurve = make_lightcurve(events, dt)
                power_spectrum = make_pds(lightcurve, segment_size)
                rms, rms_error, actual_freq_min, actual_freq_max, freq_bins, median_power, max_power = calculate_rms(
                    power_spectrum,
                    freq_min,
                    freq_max,
                )

            row["actual_freq_min"] = actual_freq_min
            row["actual_freq_max"] = actual_freq_max
            row["segments"] = int(np.max(np.atleast_1d(power_spectrum.m)))
            row["rms"] = rms
            row["rms_error"] = rms_error

            save_lightcurve_plot(lightcurve, output_root / f"{obsid}_{band}_lc.png", dt)
            save_pds_plot(power_spectrum, output_root / f"{obsid}_{band}_pds.png")

            if rms == "":
                messages.append(f"{obsid} {band} no RMS: no usable frequency bins")
            elif rms == 0.0:
                messages.append(
                    f"{obsid} {band} zero RMS: bins = {freq_bins} segments = {row['segments']} "
                    f"rate = {row['count_rate']} median power = {median_power} max power = {max_power}"
                )
            else:
                messages.append(f"{obsid} {band} done")

        except Exception as error:
            messages.append(f"{obsid} {band} failed: {error}")

        rows.append(row)

    return obsid, rows, messages


def main():
    print("Stingray version:", stingray.__version__)

    use_path_completion()
    event_list_input = ask_text("Enter cl_evt.txt path", "cl_evt.txt")
    event_list_file = Path(os.path.expanduser(event_list_input)).resolve()

    event_files = read_event_list(event_list_file)
    event_files = choose_event_files(event_files)

    if len(event_files) == 0:
        print("No observations selected")
        return

    longest_segments = {event_file: read_longest_segment(event_file) for event_file in event_files}
    minimum_segment = float(np.min(list(longest_segments.values())))
    print("Minimum data segment time:", minimum_segment, "seconds")

    dt = ask_float("Enter time bin in seconds", 0.001)
    segment_size = ask_float("Enter segment size in seconds", minimum_segment)
    freq_min = ask_float("Enter minimum frequency in Hz", 0.001)
    freq_max = ask_float("Enter maximum frequency in Hz", 100.0)
    energy_ranges = ask_energy_ranges()

    segment_label = f"{segment_size:g}s"
    checkpoint_csv = event_list_file.parent / f"RMS_results_{segment_label}.csv"
    final_csv_with_zeros = event_list_file.parent / f"Final_RMS_{segment_label}_zeros.csv"
    final_csv_without_zeros = event_list_file.parent / f"Final_RMS_{segment_label}_no_zeros.csv"

    rows = []
    if checkpoint_csv.exists() or final_csv_with_zeros.exists():
        continue_previous = ask_yes_no("Previous RMS CSV found. Continue from where it stopped? yes or no", "yes")
        if continue_previous:
            rows = load_checkpoint_rows(checkpoint_csv, final_csv_with_zeros, energy_ranges)
            done_obsids = completed_obsids(rows, energy_ranges)
            event_files = [event_file for event_file in event_files if get_obsid(event_file) not in done_obsids]
            print("Continuing from checkpoint. Completed observations:", len(done_obsids))
            if len(event_files) > 0:
                print("Next observation:", get_obsid(event_files[0]))
            else:
                print("All selected observations are already present in the CSV")
        else:
            print("Starting fresh. Existing final CSVs will be overwritten after this run.")

    short_observations = []
    for event_file in event_files:
        obsid = get_obsid(event_file)
        longest_segment = longest_segments[event_file]
        if longest_segment < segment_size:
            short_observations.append((obsid, longest_segment))

    if len(short_observations) > 0:
        print("Observations shorter than requested segment size:")
        for obsid, longest_segment in short_observations:
            print(obsid, "longest segment =", longest_segment, "seconds")

    if len(event_files) > 0:
        print("Processing", len(event_files), "observations with 4 worker processes")
        tasks = [(str(event_file), dt, segment_size, freq_min, freq_max, energy_ranges) for event_file in event_files]
        failed_tasks = {}

        with ProcessPoolExecutor(max_workers=4) as executor:
            futures = {executor.submit(process_event_file, task): task for task in tasks}
            for future in as_completed(futures):
                task = futures[future]
                event_file = Path(task[0])
                obsid = get_obsid(event_file)
                try:
                    obsid, obs_rows, messages = future.result()
                except BrokenProcessPool as error:
                    print(obsid, "worker stopped abruptly; will retry this observation one at a time:", error)
                    failed_tasks[obsid] = task
                    continue
                except Exception as error:
                    print(obsid, "failed:", error)
                    continue

                rows = [row for row in rows if str(row.get("obsid", "")) != obsid]
                rows.extend(obs_rows)
                for message in messages:
                    print(message)
                save_checkpoint(rows, checkpoint_csv)
                print("Updated checkpoint CSV:", checkpoint_csv)

        done_obsids = completed_obsids(rows, energy_ranges)
        retry_tasks = [task for obsid, task in failed_tasks.items() if obsid not in done_obsids]
        if len(retry_tasks) > 0:
            print("Retrying", len(retry_tasks), "unfinished observations one at a time")
        for task in retry_tasks:
            event_file = Path(task[0])
            obsid = get_obsid(event_file)
            try:
                obsid, obs_rows, messages = process_event_file(task)
            except Exception as error:
                print(obsid, "failed on one-at-a-time retry:", error)
                continue

            rows = [row for row in rows if str(row.get("obsid", "")) != obsid]
            rows.extend(obs_rows)
            for message in messages:
                print(message)
            save_checkpoint(rows, checkpoint_csv)
            print("Updated checkpoint CSV:", checkpoint_csv)

    order = {get_obsid(event_file): index for index, event_file in enumerate(read_event_list(event_list_file))}
    rows.sort(key=lambda row: (order.get(str(row.get("obsid", "")), len(order)), str(row.get("band", ""))))
    save_checkpoint(rows, checkpoint_csv)
    save_final_csv(rows, final_csv_with_zeros, energy_ranges)
    save_final_csv(rows, final_csv_without_zeros, energy_ranges, remove_zero_rms=True)

    print("Saved checkpoint CSV:", checkpoint_csv)
    print("Saved final CSV:", final_csv_with_zeros)
    print("Saved final CSV:", final_csv_without_zeros)


if __name__ == "__main__":
    main()
