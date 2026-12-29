# Simultaneous STN LFPs and EEGs from Human patients during a finger joystick movement task

This BIDS derivative contains simultaneous subthalamic nucleus (STN) local field potentials and scalp EEG from 12 people with Parkinson’s disease. Each person made fast out-and-back movements with a finger joystick toward one of three visual targets. The label `task-joystick` denotes this right-hand reaching task.

## Source

Flavie Torrecillos, Peter Brown and Huiling Tan. *Simultaneous STN LFPs and EEGs from Human patients during a finger joystick movement task*. University of Oxford, 2019 release (STN_LFP_and_EEG_Joystick.zip). [Dataset DOI 10.5287/bodleian:rbR9ARpjB](https://doi.org/10.5287/bodleian:rbR9ARpjB) · [Oxford Cambium record](https://data.mrc.ox.ac.uk/data-set/simultaneous-stn-lfps-and-eegs-human-patients-during-finger-joystick-movement-task).

Archive SHA-256: `89ee1e636efdf1311b263384d5d0b60ec495b15b01715a78cab5f1d159ffad5f`.

All 12 MATLAB recordings in this release were converted to continuous BrainVision files, one per participant. The ZIP, native MATLAB files and accompanying text files are omitted from this revision. The archive describes 12 participants. The participant table gives diagnosis and lead model without linking participants to the clinical table in the paper.

Please cite the dataset above and Torrecillos et al. (2018), [Modulation of Beta Bursts in the Subthalamic Nucleus Predicts Motor Performance](https://doi.org/10.1523/JNEUROSCI.1314-18.2018), *Journal of Neuroscience* 38, 8905–8917.

## Licence and attribution

The 2019 archive’s `License.txt` begins “Attribution-NonCommercial-ShareAlike 4.0 International”. The [DataCite record](https://api.datacite.org/dois/10.5287/bodleian:rbR9ARpjB) links to [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/legalcode.txt). The [Oxford University Research Archive](https://ora.ox.ac.uk/objects/uuid:ccbdf24f-42c0-45a3-b42e-eaa97b2c31ac) names the University of Oxford as the copyright holder and lists CC BY-NC-SA under Terms of use. The existing `License` field and `LICENSE` retain those terms, including attribution, noncommercial use and ShareAlike.

Oxford’s Cambium page for the same DOI lists [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), which permits commercial reuse. Both licences require attribution and ShareAlike. The commercial-use terms conflict. This BIDS conversion is distributed under CC-BY-NC-SA-4.0 matching the official Oxford University Research Archive (ORA / DataCite 10.5287/bodleian:rbR9ARpjB) record, which satisfies both CC-BY-NC-SA-4.0 and CC-BY-SA-4.0 attribution and ShareAlike requirements under non-commercial terms.

## File layout

Each `sub-*/ieeg/` directory contains a BrainVision header (`.vhdr`), sample file (`.eeg`) and marker file (`.vmrk`). The accompanying JSON describes acquisition and the TSV tables list channels, contacts and events. Each participant’s scans table points to the header. The root `task-joystick_events.json` defines the event labels.

The conversion script is `code/b3w12_convert_joystick.py`. When run on the original release, it reads back each BrainVision sample file and compares it with the source array. It prints a summary of the round-trip checks. The signal quality report is `derivatives/neuralreport/report.html`.

## Recordings and events

The paper reports acquisition with a 32-channel TMSi Porti amplifier at 2048 Hz, with a 550 Hz low-pass filter and common average reference for the LFPs. Oxford describes common reference rejection for EEG and LFP. The authors released continuous FieldTrip arrays at 1000 Hz. Conversion stored the samples as float32 at that rate. Recordings span 172.354–386.992 seconds and total 0.743 hours.

- Each recording includes eight monopolar STN contacts and seven scalp EEG sites. Contact coordinates are unavailable. The electrode tables list the contacts and hemispheres.
- The archive notes describe 19–23 channels. The actual arrays contain 19–28, including triggers, joystick signals, optional EMG and miscellaneous channels. The 28-channel recording also includes six bipolar STN derivations and one bipolar EEG derivation. Each channels table lists all signals in file order.
- Ten channels have constant values across their entire recordings. The channel tables flag five EEG channels, four EMG channels and one light-diode trigger (`Trg`) as bad. All samples are retained. The separate `Cue` channel provides the go-cue times.
- The source labels units as unknown. The BrainVision headers and channel tables use µV for DBS, EEG and EMG, inferred from signal amplitudes and the amplifier. Confirm scaling before absolute-amplitude analyses. Trigger and miscellaneous channels use `n/a` and retain their numerical scale.
- The events tables contain 600 `go_cue` events (50 rising edges of `Cue` per recording) and 11 `recording_start` events from Mark. One recording lacks Mark. The BrainVision segment markers carry no recording timestamps.

## Ethics

The [study’s Subjects section](https://pmc.ncbi.nlm.nih.gov/articles/PMC6181312/) reports the following approval and consent.

> Twelve patients (5 females) with PD gave their written informed consent to participate in the experiment, which was approved by the local ethics committees.
