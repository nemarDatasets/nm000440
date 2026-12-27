"""Convert the Oxford joystick release (10.5287/bodleian:rbR9ARpjB) to continuous BrainVision.
Run from the distributed code directory with <work_dir> <new_bids_root>.
Reuse the reviewed dataset metadata alongside this script. Regenerate QC separately.
"""
import glob, json, os, re, shutil, sys
import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from b3w3_common import wjson, write_vhdr, wtsv  # noqa: E402

W, OUT = sys.argv[1], sys.argv[2]
SRC = sorted(glob.glob(os.path.join(W, "extracted", "STN_LFP_and_EEG_Joystick", "STN_LFP_and_EEG_Joystick", "Sub*.mat")))

assert len(SRC) == 12, SRC
EEG = {"Fz", "FCz", "Cz", "Pz", "Oz", "C3", "C4"}
EMG = {"Fdi": "first dorsal interosseous EMG", "FDI": "first dorsal interosseous EMG", "FDI_": "first dorsal interosseous EMG",
       "Flex": "forearm flexor EMG", "Ext": "forearm extensor EMG"}
TRIG = {"Trg": "light-diode trigger (rise = trial start; Description.txt)", "Trg_": "light-diode trigger (rise = trial start; Description.txt)",
        "Cue": "GO signal (Description.txt); rising edges written to events.tsv as go_cue",
        "Mark": "start-of-recording marker (Description.txt); written to events.tsv as recording_start"}
JOY = {"JoyX": "joystick X coordinate", "JoyY": "joystick Y coordinate", "X": "joystick X coordinate (release label X)",
       "Y": "joystick Y coordinate (release label Y)", "X_": "joystick X coordinate (release label X_)", "Y_": "joystick Y coordinate (release label Y_)",
       "Pos": "joystick total displacement from the centre (Description.txt)"}


def ctype(n):
    if n in EEG:
        return "EEG", "scalp EEG electrode %s (common reference recording)" % n
    if n == "C3C4":
        return "EEG", "scalp EEG bipolar derivation C3-C4 as provided in the release"
    if re.fullmatch(r"[LR][0-4]", n):
        return "DBS", "STN LFP, %s hemisphere, contact %s of a Medtronic 3389 lead, monopolar (common reference)" % ("left" if n[0] == "L" else "right", n[1])
    if re.fullmatch(r"[LR][0-4][LR][0-4]", n):
        return "DBS", "STN LFP bipolar derivation %s-%s as provided in the release" % (n[:2], n[2:])
    if n in EMG:
        return "EMG", EMG[n]
    if n in TRIG:
        return "TRIG", TRIG[n]
    if n in JOY:
        return "MISC", JOY[n]
    return "MISC", "release channel '%s', not described in Description.txt" % n


def h5str(ds):
    return "".join(chr(int(c)) for c in np.asarray(ds[()]).ravel(order="F"))


def h5cell(f, ds):
    return [h5str(f[r]) for r in np.asarray(ds[()]).ravel(order="F")]


def rises(x):
    b = x > 0.5
    return np.where(b[1:] & ~b[:-1])[0] + 1 if b.size > 1 else np.array([], int)


rep = {"recordings": []}
os.makedirs(OUT, exist_ok=True)
parts = []
for subn, fn in enumerate(SRC, 1):
    sub = "sub-%02d" % subn
    with h5py.File(fn, "r") as f:
        g = f["data_cont"]
        lab = h5cell(f, g["label"])
        X = f[np.asarray(g["trial"][()]).ravel()[0]][()]
        if X.shape[0] != len(lab):
            X = X.T  # HDF5 stores MATLAB (nch x ns) as (ns x nch)
        X = np.asarray(X, dtype=np.float64)
        fs = float(np.asarray(g["fsample"][()]).ravel()[0])
        T = f[np.asarray(g["time"][()]).ravel()[0]][()].ravel()
        units_src = h5cell(f, g["hdr"]["chanunit"])
    assert X.shape[0] == len(lab) and X.shape[1] == T.size
    dt = np.diff(T)
    cont = bool(np.all(np.abs(dt - 1 / fs) < 0.1 / fs))
    stem = f"{sub}_task-joystick"
    D = os.path.join(OUT, sub, "ieeg")
    os.makedirs(D, exist_ok=True)
    X32 = np.ascontiguousarray(X.T.astype("<f4"))
    X32.tofile(os.path.join(D, stem + "_ieeg.eeg"))
    types = [ctype(n) for n in lab]
    units = ["µV" if kind in {"DBS", "EEG", "EMG"} else "n/a" for kind, _ in types]
    write_vhdr(os.path.join(D, stem + "_ieeg"), len(lab), fs, lab, units,
               comment="Continuous FieldTrip data, float32. See README.md for inferred units.")
    back = np.fromfile(os.path.join(D, stem + "_ieeg.eeg"), dtype="<f4").reshape(-1, len(lab)).T.astype(np.float64)
    rel = np.max(np.abs(back - X), axis=1) / np.maximum(np.max(np.abs(X), axis=1), 1e-30)
    rt = back.shape == X.shape and bool(np.all(rel < 1e-6))
    rows = []
    for n, (t, d), unit, signal in zip(lab, types, units, X32.T):
        flat = np.ptp(signal) == 0
        rows.append([n, t, unit, "n/a", "n/a", fs, ("left STN" if n[0] == "L" else "right STN") if t == "DBS" else "n/a",
                     "bad" if flat else "good", "flat signal" if flat else "n/a", d])
    wtsv(os.path.join(D, stem + "_channels.tsv"), ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "group", "status", "status_description", "description"], rows)
    ev = []
    if "Cue" in lab:
        for s in rises(X[lab.index("Cue")]):
            ev.append([round(s / fs, 6), 0.0, "go_cue", int(s)])
    if "Mark" in lab:
        for s in np.where(X[lab.index("Mark")] > 0.5)[0]:
            ev.append([round(s / fs, 6), 0.0, "recording_start", int(s)])
    ev.sort(key=lambda r: r[0])
    wtsv(os.path.join(D, stem + "_events.tsv"), ["onset", "duration", "trial_type", "sample"], ev)
    ncnt = {k: sum(1 for t, _ in types if t == k) for k in ("DBS", "EEG", "EMG", "TRIG", "MISC")}
    wjson(os.path.join(D, stem + "_ieeg.json"), {
        "TaskName": "joystick",
        "TaskDescription": "Visually cued finger-joystick reaching task with the right hand: rapid out-and-back movements towards one of three targets after a GO cue; 50 trials (Description.txt; Torrecillos et al. 2018).",
        "Instructions": "Respond as fast as possible after the GO cue by moving the cursor toward the green target in a ballistic and straight movement (Description.txt).",
        "SamplingFrequency": fs, "PowerLineFrequency": 50,
        "SoftwareFilters": {"Resampling": {"Description": "recorded at 2048 Hz, downsampled to 1000 Hz by the authors in FieldTrip (Torrecillos et al. 2018); the FieldTrip cfg stored with the data lists no filter"}},
        "HardwareFilters": {"LowPass": {"CutoffHz": 550, "Description": "TMSi Porti amplifier low-pass (Torrecillos et al. 2018)"}},
        "iEEGReference": "common reference ('recorded with common reference rejection'; Cambium record and Description.txt); 'common average referenced' in Torrecillos et al. 2018; ground on the wrist/forearm",
        "iEEGGround": "wrist / left forearm (Cambium record; Torrecillos et al. 2018)",
        "Manufacturer": "TMS International", "ManufacturersModelName": "Porti (32 channels)",
        "iEEGPlacementScheme": "bilateral STN DBS leads (Medtronic 3389), externalised 3-6 days after surgery",
        "ElectrodeManufacturer": "Medtronic", "ElectrodeManufacturersModelName": "3389",
        "RecordingType": "continuous", "RecordingDuration": round(X.shape[1] / fs, 3),
        "DBSChannelCount": ncnt["DBS"], "EEGChannelCount": ncnt["EEG"], "EMGChannelCount": ncnt["EMG"], "TriggerChannelCount": ncnt["TRIG"],
        "MiscChannelCount": ncnt["MISC"], "ECOGChannelCount": 0, "SEEGChannelCount": 0,
        "ElectricalStimulation": False,
    })
    wtsv(os.path.join(OUT, sub, f"{sub}_scans.tsv"), ["filename", "acq_time"], [[f"ieeg/{stem}_ieeg.vhdr", "n/a"]])
    # electrodes: physical contacts (monopolar labels + contacts of bipolar labels)
    con = []
    for n in lab:
        for c in re.findall(r"[LR][0-4]", n) if re.fullmatch(r"[LR][0-4]([LR][0-4])?", n) else []:
            if c not in con:
                con.append(c)
    con.sort(key=lambda c: (c[0], c[1]))
    wtsv(os.path.join(D, f"{sub}_space-Other_electrodes.tsv"), ["name", "x", "y", "z", "size", "group", "hemisphere", "region_stated", "manufacturer", "model"],
         [[c, "n/a", "n/a", "n/a", "n/a", "left STN" if c[0] == "L" else "right STN", "L" if c[0] == "L" else "R",
           "subthalamic nucleus (DBS target stated in the record and paper; not localised)", "Medtronic", "3389"] for c in con])
    wjson(os.path.join(D, f"{sub}_space-Other_electrodes.json"), {"SpatialReference": "none: no electrode coordinates are included in the source release (x, y, z = n/a)",
        "hemisphere": {"Description": "Hemisphere of the lead (from the release channel label L/R)"},
        "region_stated": {"Description": "Target nucleus stated by the source; no coordinates or post-operative localisation are released"},
        "manufacturer": {"Description": "Lead manufacturer (Torrecillos et al. 2018: all patients Medtronic 3389)"}, "model": {"Description": "Lead model"}})
    wjson(os.path.join(D, f"{sub}_space-Other_coordsystem.json"), {"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "n/a",
                                                                  "iEEGCoordinateSystemDescription": "No contact coordinates are released. Contacts are listed with x, y, z = n/a; contact names as in the release labels (L0-L3/R0-R3 or L1-L4/R1-R4; the release does not state which contact is most ventral)."})
    parts.append([sub, "Parkinson's disease", "Medtronic 3389 (bilateral STN)"])
    rep["recordings"].append(dict(sub=sub, stem=stem, n_ch=len(lab), labels=lab, sfreq=fs, n_samples=int(X.shape[1]),
                                  duration_s=X.shape[1] / fs, time_axis_uniform=cont, n_go_cue=sum(1 for e in ev if e[2] == "go_cue"),
                                  types=ncnt, src_units=sorted(set(units_src)), max_rel_err=float(rel.max()), roundtrip_ok=rt))
    print(stem, len(lab), X.shape[1], fs, "cont", cont, "ev", len(ev), "rt", rt, flush=True)
wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "diagnosis", "dbs_lead"], parts)
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for name in ("participants.json", "task-joystick_events.json", "dataset_description.json",
             "README.md", "CHANGES", ".bidsignore", ".gitattributes", "LICENSE"):
    shutil.copy(os.path.join(root, name), OUT)
os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
for fn in (os.path.abspath(__file__), os.path.join(os.path.dirname(os.path.abspath(__file__)), "b3w3_common.py")):
    shutil.copy(fn, os.path.join(OUT, "code", os.path.basename(fn)))
print(json.dumps({"recordings_checked": len(rep["recordings"]),
                  "max_relative_error": max(r["max_rel_err"] for r in rep["recordings"])}))
hrs = sum(r["duration_s"] for r in rep["recordings"]) / 3600
print(json.dumps({"recordings": len(rep["recordings"]), "hours": hrs,
                  "rt_all": all(r["roundtrip_ok"] for r in rep["recordings"])}))
