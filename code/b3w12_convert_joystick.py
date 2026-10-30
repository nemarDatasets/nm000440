"""d3-mrc-joystick (Oxford MRC BNDU / Cambium doi:10.5287/bodleian:rbR9ARpjB; Torrecillos, Brown, Tan) -> iEEG-BIDS DERIVATIVE.

Release (probe Job ieeg-b3w12-jsst-probe2-1008070908): 12 FieldTrip v7.3 .mat files Sub01..Sub12, struct data_cont with one
continuous 'trial' (channels x samples, 172-387 s at 1000 Hz, uniform time axis, cfg.continuous='yes', all cfg filters 'no').
Torrecillos et al. 2018 (J Neurosci 38:8905): recorded with a TMSi Porti at 2048 Hz (low-pass 550 Hz, common average
reference), 'downsampled to 1000 Hz' in FieldTrip before analysis; cfg.dataformat 'ced_spike6mat' (Spike2 MATLAB export).
=> resampled by the authors: DERIVATIVE (values written unchanged as float32).
Channels: 7 scalp EEG, 8 monopolar STN LFP contacts (Medtronic 3389, L0-L3/L1-L4 + R...), joystick, Trg/Cue/Mark, EMG (some).
Units are not stated (FieldTrip hdr.chanunit 'unknown') -> channels.tsv units n/a.
Events: rising edges of the binary 'Cue' channel (GO cue; 50 per subject) and the single 'Mark' sample (recording start).
sourcedata/bndu: Description.txt, License.txt and the 12 .mat files; the only date-like fields (MAT header 'Created on' and
FieldTrip cfg.callinfo.calltime, processing date 2018-04) get day 01, all signal bytes unchanged (verified by h5py compare).
Usage: python b3w12_convert_joystick.py <work_dir> <bids_root>
"""
import glob, json, os, re, shutil, sys
import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from b3w3_common import wjson, write_vhdr, wtsv, scrub_mat_header, sha256_file  # noqa: E402

W, OUT = sys.argv[1], sys.argv[2]
SRC = sorted(glob.glob(os.path.join(W, "extracted", "STN_LFP_and_EEG_Joystick", "STN_LFP_and_EEG_Joystick", "Sub*.mat")))
XD = os.path.dirname(SRC[0])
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
SD = os.path.join(OUT, "sourcedata", "bndu")
os.makedirs(SD, exist_ok=True)
scrub = []
parts = []
for fn in SRC:
    subn = int(re.search(r"Sub(\d+)", os.path.basename(fn)).group(1))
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
    write_vhdr(os.path.join(D, stem + "_ieeg"), len(lab), fs, lab, ["n/a"] * len(lab),
               comment="b3w12_convert_joystick.py: FieldTrip data_cont.trial of %s, values unchanged as float32 (unit not stated in the release)" % os.path.basename(fn))
    back = np.fromfile(os.path.join(D, stem + "_ieeg.eeg"), dtype="<f4").reshape(-1, len(lab)).T.astype(np.float64)
    rel = np.max(np.abs(back - X), axis=1) / np.maximum(np.max(np.abs(X), axis=1), 1e-30)
    rt = back.shape == X.shape and bool(np.all(rel < 1e-6))
    types = [ctype(n) for n in lab]
    rows = []
    for n, (t, d) in zip(lab, types):
        rows.append([n, t, "n/a", "n/a", "n/a", fs, ("left STN" if n[0] == "L" else "right STN") if t == "DBS" else "n/a", "good", "n/a", d])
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
    parts.append([sub, os.path.basename(fn).replace(".mat", ""), "Parkinson's disease", "Medtronic 3389 (bilateral STN)"])
    rep["recordings"].append(dict(src=os.path.basename(fn), sub=sub, stem=stem, n_ch=len(lab), labels=lab, sfreq=fs, n_samples=int(X.shape[1]),
                                  duration_s=X.shape[1] / fs, time_axis_uniform=cont, n_go_cue=sum(1 for e in ev if e[2] == "go_cue"),
                                  types=ncnt, src_units=sorted(set(units_src)), max_rel_err=float(rel.max()), roundtrip_ok=rt))
    print(stem, len(lab), X.shape[1], fs, "cont", cont, "ev", len(ev), "rt", rt, flush=True)
    # sourcedata copy with day-01 dates
    dst = os.path.join(SD, os.path.basename(fn))
    b = open(fn, "rb").read()
    nb, ch = scrub_mat_header(b)
    open(dst, "wb").write(nb)
    with h5py.File(dst, "r+") as f:
        ct = f["data_cont/cfg/callinfo/calltime"]
        v = ct[()].copy()
        old = v.ravel().tolist()
        v.ravel()[2] = 1.0
        ct[...] = v
    with h5py.File(fn, "r") as a, h5py.File(dst, "r") as c:
        same = np.array_equal(a[np.asarray(a["data_cont/trial"][()]).ravel()[0]][()], c[np.asarray(c["data_cont/trial"][()]).ravel()[0]][()])
    scrub.append(dict(file=os.path.basename(fn), header_changed=ch, calltime_old_ymd=old[:3], calltime_new_ymd=[old[0], old[1], 1.0], signal_identical=bool(same),
                      src_sha256=sha256_file(fn), sourcedata_sha256=sha256_file(dst)))
    assert same
for t in ("Description.txt", "License.txt"):
    shutil.copy(os.path.join(XD, t), os.path.join(SD, t))
rep["sourcedata_scrub"] = scrub
wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "source_file", "diagnosis", "dbs_lead"], parts)
wjson(os.path.join(OUT, "participants.json"), {
    "source_file": {"Description": "File name in the Cambium release (STN_LFP_and_EEG_Joystick.zip)"},
    "diagnosis": {"Description": "Parkinson's disease (record)"},
    "dbs_lead": {"Description": "Lead model, Torrecillos et al. 2018 (all patients)"}})
wjson(os.path.join(OUT, "task-joystick_events.json"), {
    "trial_type": {"Description": "Event type", "Levels": {"go_cue": "rising edge of the release 'Cue' channel (GO signal, target appearance)",
                                                          "recording_start": "sample where the release 'Mark' channel is 1 (start of the recording)"}},
    "sample": {"Description": "0-based sample index at 1000 Hz"}})
os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
for fn in (os.path.abspath(__file__), os.path.join(os.path.dirname(os.path.abspath(__file__)), "b3w3_common.py")):
    shutil.copy(fn, os.path.join(OUT, "code", os.path.basename(fn)))
json.dump(rep, open(os.path.join(OUT, "code", "conversion_report.json"), "w"), indent=1)
hrs = sum(r["duration_s"] for r in rep["recordings"]) / 3600
DOI = "10.5287/bodleian:rbR9ARpjB"
wjson(os.path.join(OUT, "dataset_description.json"), {
    "Name": "Simultaneous STN LFPs and EEG from Parkinson's disease patients during a finger joystick task (Torrecillos et al. 2018; derivative, 1000 Hz)",
    "BIDSVersion": "1.10.0", "DatasetType": "derivative", "License": "CC-BY-NC-SA-4.0",
    "Authors": ["Flavie Torrecillos", "Peter Brown", "Huiling Tan"],
    "Acknowledgements": "Data collected and shared by the MRC Brain Network Dynamics Unit, University of Oxford (Tan Group).",
    "HowToAcknowledge": "Cite the dataset (Torrecillos F, Brown P, Tan H. University of Oxford, 2019, doi:10.5287/bodleian:rbR9ARpjB) and Torrecillos F, et al. (2018) Modulation of Beta Bursts in the Subthalamic Nucleus Predicts Motor Performance. J Neurosci 38(41):8905-8917, doi:10.1523/JNEUROSCI.1314-18.2018.",
    "Funding": ["Medical Research Council (MR/P012272/1, MC_UU_12024/1)", "Rosetrees Trust", "National Institute for Health Research Oxford Biomedical Research Centre"],
    "ReferencesAndLinks": ["https://doi.org/" + DOI, "https://doi.org/10.1523/JNEUROSCI.1314-18.2018",
                           "https://data.mrc.ox.ac.uk/data-set/simultaneous-stn-lfps-and-eegs-human-patients-during-finger-joystick-movement-task"],
    "Keywords": ["subthalamic nucleus", "local field potential", "EEG", "beta bursts", "joystick", "reaching", "Parkinson's disease", "deep brain stimulation"],
    "SourceDatasets": [{"DOI": "doi:" + DOI, "URL": "https://data.mrc.ox.ac.uk/data-set/simultaneous-stn-lfps-and-eegs-human-patients-during-finger-joystick-movement-task", "Version": "2019 release (STN_LFP_and_EEG_Joystick.zip, sha256 89ee1e63...)"}],
    "GeneratedBy": [{"Name": "Authors' processing", "Description": "TMSi Porti recordings at 2048 Hz exported via Spike2 and downsampled to 1000 Hz in FieldTrip (Torrecillos et al. 2018); one continuous FieldTrip structure per patient, no filtering listed in the stored cfg."},
                    {"Name": "b3w12_convert_joystick.py", "Description": "Repackaging to BrainVision float32 with values unchanged; GO-cue and recording-start events from the release trigger channels; code in code/."}],
})
open(os.path.join(OUT, "README"), "w").write(f"""# Simultaneous STN LFPs and EEG during a finger joystick task (Torrecillos et al. 2018) - DERIVATIVE

Local field potentials from the subthalamic nucleus (STN) and simultaneous scalp EEG recorded from 12 patients with
Parkinson's disease (5 female) a few days after DBS surgery, while the leads were externalised. Patients performed a visually
cued finger-joystick reaching task with the right hand: after a GO cue (a green target at one of three positions) they made a
fast out-and-back movement towards it, 50 trials per patient. The data were first analysed in Torrecillos et al. (2018).

THIS IS A DERIVATIVE DATASET. The authors recorded at 2048 Hz (TMSi Porti, low-pass 550 Hz, common reference, ground on the
wrist/forearm) and released the data downsampled to 1000 Hz as FieldTrip structures. The values are repackaged unchanged.

## Source
- Torrecillos F, Brown P, Tan H. "Simultaneous STN LFPs and EEGs from Human patients during a finger joystick movement task".
  University of Oxford (MRC Brain Network Dynamics Unit data sharing platform), 2019. doi:{DOI}
- Torrecillos F, Tinkhauser G, Fischer P, Green AL, Aziz TZ, Foltynie T, Limousin P, Zrinzo L, Ashkan K, Brown P, Tan H (2018).
  Modulation of Beta Bursts in the Subthalamic Nucleus Predicts Motor Performance. J Neurosci 38(41):8905-8917.
  doi:10.1523/JNEUROSCI.1314-18.2018
- Funding (record): Medical Research Council (MR/P012272/1, MC_UU_12024/1), Rosetrees Trust, NIHR Oxford Biomedical Research Centre.

## Licence
CC BY-NC-SA 4.0. The sources disagree (checked Oct 2026):
- License.txt inside the released zip (copy in sourcedata/bndu/) is the CC BY-NC-SA 4.0 legal code; its first line reads
  "Attribution-NonCommercial-ShareAlike 4.0 International".
- The archive record that the DOI resolves to (Oxford University Research Archive, doi:10.5287/bodleian:rbR9ARpjB) states under
  "Terms of use": "Licence: CC Attribution-NonCommercial-ShareAlike (CC BY-NC-SA)"; its DataCite metadata gives the
  rights as "Bespoke licence" with the URI https://creativecommons.org/licenses/by-nc-sa/4.0/legalcode.txt.
- The MRC BNDU data-sharing page of the dataset (https://data.mrc.ox.ac.uk/data-set/simultaneous-stn-lfps-and-eegs-human-patients-during-finger-joystick-movement-task) states under "Terms":
  "Attribution-ShareAlike 4.0 International (CC BY-SA 4.0)".
We apply CC BY-NC-SA 4.0, the licence of the released files and of the archive record (and the more restrictive one: no
commercial use). Only the data owners can reconcile the MRC BNDU page with it.

## Contents
- {len(rep['recordings'])} patients (`sub-01`..`sub-12` = release files Sub01..Sub12), one continuous recording each
  (`task-joystick`, 172-387 s, {hrs:.2f} h in total, 1000 Hz). Each file holds one continuous segment with a uniform time axis.
- Channels (types in channels.tsv, release labels kept):
  - DBS: 8 monopolar STN contacts per patient (Medtronic 3389, labelled L0-L3/R0-R3 or L1-L4/R1-R4 depending on the
    patient). sub-08 also has release bipolar derivations (L1L2 ... R3R4).
  - EEG: Fz, FCz, Cz, Pz, Oz, C3, C4 (sub-08 also C3C4).
  - EMG: FDI, forearm flexor and extensor where recorded.
  - TRIG: Trg (light diode, rise = trial start), Cue (GO signal), Mark (start of recording).
  - MISC: joystick position (JoyX/JoyY, X/Y, Pos = displacement from the centre) and the channels the release does not
    describe ('Virtual', 'Eye', 'IndE', '1', '1_'), kept as released.
- Units are not stated in the release (FieldTrip hdr.chanunit 'unknown'), so channels.tsv lists units as n/a. The values are
  unchanged.
- events.tsv: `go_cue` = rising edges of the Cue channel (50 per patient), `recording_start` = the Mark sample.
- electrodes.tsv: the STN contacts with x, y, z = n/a, hemisphere and the stated target. No coordinates are released.
- participants.tsv: diagnosis and lead model only. Torrecillos et al. (2018) Table 1 gives sex, age, disease duration, UPDRS and
  medication per case, but the release does not say which case number each file is (the FieldTrip cfg refers to internal
  files 'Sub05_NoErr' ... 'Sub16_NoErr'), so we do not assign them. Group level (paper): 12 patients, 5 female, age 63.8 years
  (range 56-70), disease duration 10.8 years (range 4-17), all right handed, on usual dopaminergic medication, recorded 3-6 days
  after surgery.

## sourcedata/bndu
Description.txt, License.txt and the 12 original .mat files. Only the date-like processing metadata were changed: the MAT
header 'Created on' date and FieldTrip cfg.callinfo.calltime (2018-04) have their day set to 01. The signal arrays are
byte-identical to the release (checked). SHA-256 of the original and the edited files: code/conversion_report.json.

## Privacy
No names, hospital identifiers or recording dates are in the release. The processing metadata carry the author's user name
and lab file paths, which are not patient identifiers, and processing dates, whose day was set to 01.
""")
open(os.path.join(OUT, "CHANGES"), "w").write("1.0.0 2026-10-08\n  - Repackaging of Cambium doi:10.5287/bodleian:rbR9ARpjB (derivative) for NEMAR.\n")
open(os.path.join(OUT, ".bidsignore"), "w").write("code/\n")
print(json.dumps({"recordings": len(rep["recordings"]), "hours": hrs, "rt_all": all(r["roundtrip_ok"] for r in rep["recordings"]),
                  "cont_all": all(r["time_axis_uniform"] for r in rep["recordings"]), "scrub_ok": all(s["signal_identical"] for s in scrub)}))
print("CONVERT_DONE")
