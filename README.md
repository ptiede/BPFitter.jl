# BPFitter.jl

**Note this README was written with the aid of Claude. If there is an issue please file it on GitHub.**

Joint bandpass calibration of HOPS-fringed VLBI tracks, built on
[Gustavo](https://github.com/ptiede/Gustavo.jl).

The goal of this package is to correct residual issues in the EHT-HOPS pipeline,
specifically for EHT data that has both ALMA pre-polconvert and NOEMA, which
often causes issues with the data. The main things we try to correct for are 
residual delays/bandpass at sites, or relative delay breaks between two feeds. 
In addition, we do a very small fringe fit on the data to detect any residual
delays in the data. 

This repo contains various scripts built upon `Gustavo` which provides the basic
functions and interface. Solutions are saved as zarr files. 

## Install

BPFitter needs Julia 1.13 or later thanks to its *app* functionality. 

Install the `bpfit` app with
```
pkg> app add https://github.com/ptiede/BPFitter.jl
```

Julia puts the app in `~/.julia/bin`, which must be on the `PATH`. Update it
with `pkg> app update BPFitter`.

## Functionality

This repo provides functionality through several subfunctions in the `bpfit` function.
To run the function, specify a configuration TOML file. An example is provided in `examples/campaign.toml`



The current functions are:
```
bpfit inspect campaign.toml            # sources, stations, timeline, dead channels, sub-array overlaps, odd SEFDs
bpfit sefd    campaign.toml            # simulate ANTAB files for tracks that have none
bpfit breaks  campaign.toml            # suggest bandpass breaks; writes a table and plots for review
bpfit solve   campaign.toml            # solve; writes solutions, χ² tables and plots
bpfit apply   campaign.toml            # write corrected uvfits from the saved solutions
bpfit plot    campaign.toml            # redraw the solution and delay plots from the saved solutions
bpfit run     campaign.toml [track…]   # sefd where needed, solve, apply, per track
```
Each command runs on the named tracks, or on all of them, one after another in
one Julia process: the code is compiled for the first track only, which on a
small track is most of the time a command takes. Run a single track per call
to keep a failure on one track from stopping the others.


Some additional notes are below

## Apriori Calibration

There are two ways to provide a priori amplitude information i.e., SEFDs, which include gain dpfu's, system temperatures, etc.
The first preferred way is to provide a standard EHT metadata package. We assume you the user have access to this. 

The second way if the metadata package is unavailable is to simulate it with [ngehtsim](https://github.com/Smithsonian/ngehtsim) (its `refactor` branch),
which BPFitter runs with [uv](https://docs.astral.sh/uv/). This assumes that a user has `uv` installed and in its `PATH`.

### File layout

We assume that tracks are organized into distinct folders. That is, all the sources in a
single EHT track will be assumed to be in a single folder. This is important because we 
assume a priori (i.e., unless breaks are put in) that the bandpass is constant across all
sources. We do this to transfer bandpass solutions from strong calibration targets to weak ones. 
If you really want an independent bandpass per scan, you can manually put breaks in between each scan.


In more detail, `bpfit` reads one folder of HOPS uvfits per track and one ANTAB file per
track, wherever the campaign file's `data` and `antab` patterns point. Paths in
the campaign file are relative to it. A layout that matches
[`examples/campaign.toml`](examples/campaign.toml):

```
campaign.toml
data/
  hops/
    track1/                       # data = "data/hops/{track}"
      hops_track1_SRC1.uvfits     # one file per source
      hops_track1_SRC2.uvfits
    track2/
  antab/
    t1.AN                         # antab = "data/antab/{label}.AN"
    t2.AN
```

- A track's folder holds one uvfits per source, we assume that we have not band 
  averaged the data, e.g., there are 32 EHT IFs (or SPWs or HOPS channels depending on your preferred language)
  The source is the file's object name, and its scans are numbered within the file. Files whose names
  contain `+avg`, `_corr` or `_bpcal` are left out, and so are those ending in
  `_<source>.uvfits` or `_<source>.<tag>.uvfits` (such as `.apriori.uvfits`) for a
  source in `skip_sources`.
- A track whose ANTAB file is missing takes the SEFDs `bpfit sefd` simulates,
  written to its `output` folder as `simulated.AN`.

Each track's outputs go to its `output` and `corrected` folders as specified in the TOML file:

```
bpfit/track1/                     # output = "bpfit/{track}"
  chi2.txt  chi2_*.png            # fit tables and plots (solve)
  timeline.txt
  phase_<A>-<B>.png  amp_<A>-<B>.png
  solution_phase.png  solution_amp.png
  break_delta.txt                                           # with breaks
  scan_delays.png                 # with scan_delays
  bandpass.zarr  scan_delays.zarr  adhoc.zarr  # solutions, read by apply
  break_suggestions/              # breaks: suggestions.txt and a plot per step
  simulated.AN                    # sefd
  simulated_overrides.toml        # sefd, with ngehtsim overrides
data/bpcal/track1/                # corrected = "data/bpcal/{track}"
  hops_track1_SRC1_bpcal.uvfits   # apply and run, named by export_name
data/bpcal_avg/track1/            # averaged = "data/bpcal_avg/{track}"
  hops_track1_SRC1_bpcal_avg.uvfits  # apply and run, named by averaged_name
```

### What `bpfit solve` does

1. Load every source's uvfits for the track, put the visibilities in janskys
   from the ANTAB system temperatures and gain curves, and apply the configured
   flags.
2. Solve one bandpass per station and feed (cut at its breaks) over all
   sources, with an explicit per-scan, per-baseline source term. The phase and
   log-amplitude of each segment are Ornstein–Uhlenbeck processes along
   frequency, with their correlation bandwidth and amplitude fit to the data.
3. Fit, on the bandpass-corrected data, a delay and a rate per station and
   scan and each feed's delay offset from the first feed per scan, apply them,
   and solve again, with per-scan terms for any station configured with
   `scan_terms`. A delay that jumps from one scan to the next, on one feed or
   both, needs no flag or break. The fringe searches cover rates within
   ±50 mHz, since the input is already fringe-fit.
4. Apply the solution and report the goodness of fit against the data without
   it.

### Breaks

`bpfit breaks` starts from the breaks in the campaign file, if any, and:

1. solves the track and, for each station, splits every baseline to it at each
   gap between its scans. The F ratio of a two-sided fit against one mean
   spectrum peaks at a step, and the ratio of the two means is the change
   across it. Each station's local maxima of that F whose change, the median
   over its baselines, reaches `min_shape_deg` in phase or
   `min_scatter_percent` in amplitude are its candidates, ranked by that F.
   A step of another station shows on one baseline only, so its median change
   stays small;
2. refits the track with each of the best `tries` candidates added and keeps
   the one with the largest F = (Δχ²/Δp)/(χ²/ν) if it reaches `min_F` (and the
   1 − α quantile of F(Δp, ν)) and its change in the refit reaches one of the
   sizes. The residuals carry structure from scan to scan, so almost any cut
   passes the quantile alone; `min_F` sets a higher floor. At high
   signal-to-noise a change of a degree passes it too; the sizes keep the
   search to large changes;
3. repeats until no candidate passes, then retests every break against the
   solve with all of them and drops any that no longer pass.

Every solve of the search uses the per-scan delays of one solve with the
configured breaks.

It writes `<output>/break_suggestions/`: `suggestions.txt`, one row per break
or candidate with its F test, the size of the bandpass change across it per
feed and the sources observed around it, and one plot per row of the phase and
amplitude change against frequency. Judge each by the size of its change and
whether it lines up with a change of sources. To adopt breaks, add them to the track's
`breaks` in the campaign file; the table ends with the entry that adopts all
the suggestions.

## Workflow

A new campaign usually goes through these steps, one track at a time.

1. **Write the campaign file.** Start from
   [`examples/campaign.toml`](examples/campaign.toml): the `data`, `antab` and
   `output` paths, and a `[tracks.<name>]` table per track. The
   [configuration reference](#configuration-reference) lists every key.
2. **Inspect the raw data.** `bpfit inspect campaign.toml <track>` reads the
   uvfits and prints what the campaign file needs:
   - channels that read no signal on a station or feed: flag them with
     `feed_flags` or `station_flags`;
   - sources observed at the same time by two sub-arrays: list one in
     `skip_sources`;
   - scans whose ANTAB SEFD is more than 3× above or below that of the
     station's nearby scans of the same source: often a failed measurement,
     but also a source rising or setting fast or a step in a station's
     calibration, so look before flagging them with `scan_flags`;
   - the scan timeline and whether the ANTAB file is there.
3. **SEFDs.** A track whose `antab` file is missing takes simulated SEFDs:
   `bpfit sefd` writes `<output>/simulated.AN` with ngehtsim (`run` does this
   when needed). These set the amplitude scale and the relative weight of the
   baselines; they hardly change the bandpass shape.
4. **Solve without breaks.** `bpfit solve campaign.toml <track>`, then read
   `chi2.txt` and the plots (see [Outputs](#outputs)). A station whose
   `tss/dof` stays well above 1 after the solve is the first place to look
   for a break, a bad channel or a bad scan. Below the totals, `chi2.txt` has
   three tables that point to the usual fixes:
   - **per source**: how well each source's scans fit. The sum of squares
     grows with signal-to-noise, so bright sources stand highest; compare a
     source with others of similar brightness. `chi2_sources.png` shows each
     source's mean corrected residual spectrum. The bandpass is common to all
     sources, so a source with a spectral feature of its own (an absorption
     line along its line of sight, for example), or one that changes within
     its scans, pulls the solved bandpass toward it: it shows
     the feature with one sign and every other source shows it with the
     opposite sign. List such a source in `apply_only_sources`: it is
     corrected with the solved bandpass but does not enter the solve;
   - **scans that fit worst on a station**: a scan far above the station's
     typical scan, with the baseline carrying most of it. If one baseline
     carries it, flag that baseline (`scan_flags` with both stations); if it
     is spread over the station's baselines, the station's data in the scan
     are corrupt: flag the station. If the station's bandpass
     changed during it, `bpfit breaks` may suggest breaks on either side,
     which give the scan a bandpass of its own;
   - **channel edges** where a baseline's phase steps differently from scan
     to scan: when the baselines of one station show the same edges, its
     phase slope restarts at fixed channel blocks; fit per-scan terms over
     those blocks with `scan_terms`. The groups must cover the band from
     channel 1; a group of one channel has no slope to fit its delay to, so
     flag that channel too.

   A baseline with very high signal-to-noise, such as one between two
   stations at the same site, can stay many times above 1 after the
   correction from residuals of a degree or a percent that change from scan
   to scan. `chi2_baselines.png` shows such a baseline standing alone; no
   break or flag removes it, and residuals of that size are within the
   systematic errors usually assigned to VLBI data.

   Make these changes and solve again before looking for breaks: a source or
   scan the model cannot fit raises the χ² every break is tested against.
5. **Look for breaks.** `bpfit breaks campaign.toml <track>` and review
   `<output>/break_suggestions/` (see [Reviewing break
   suggestions](#reviewing-break-suggestions)). Add the breaks you accept to the
   track's `breaks` and solve again.
6. **Apply.** `bpfit apply campaign.toml <track>` writes one corrected uvfits
   per source to `corrected`, from the solution `solve` saved, and with
   `averaged` set, a copy of each averaged over the band and over
   `average_seconds` within each scan.

Once a campaign file is settled, `bpfit run campaign.toml` repeats steps 3, 4
and 6 for every track.

## Outputs

`solve` writes to the track's `output` folder:

| file | what it holds |
|---|---|
| `chi2.txt` | the goodness of fit of the scan averages, with no bandpass and with the solved one: each scan's spectrum against its own band mean, as a sum of squares per degree of freedom, in total, per station and per feed pair. Near 1 is a spectrum the model explains down to the noise. Then the fit per source and per baseline, the scans that fit worst on each station, and the channel edges where a baseline's phase steps differently from scan to scan (see [Workflow](#workflow), step 4). |
| `chi2_scans.png` | each station's fit (tss/dof, 1 is the noise) in each scan, scans in time order with the sources marked; the scans furthest above their station's median are numbered and listed under the plot, with the baseline that carries most of each |
| `chi2_baselines.png` | every baseline at once, as station-by-station grids of the fit before and after the correction and of how much the bandpass changes it (also a table in `chi2.txt`) |
| `chi2_sources.png` | each source's mean corrected residual spectrum, with its correlation `r` with the other sources'; the title names any source whose residual is the opposite of the others' |
| `chi2_edges.png` | the scan-to-scan spread of the phase step at each channel edge of each baseline; the title names any station whose baselines share edges |
| `timeline.txt` | every scan with its source, time span and stations, and the gaps a break could go in |
| `phase_<A>-<B>.png`, `amp_<A>-<B>.png` | each scan's spectrum on one baseline before and after the correction, for the busiest baselines of `watch_stations`, the four baselines that fit worst after it, and the two the solved bandpass changes most |
| `solution_phase.png`, `solution_amp.png` | the solved bandpass of every station and feed, one trace per interval between breaks |
| `break_delta.txt` | how much each station's bandpass moves across each break (with breaks): span, delay and its ramp across the band, shape and amplitude scatter per feed |
| `scan_delays.png` | each station's per-scan delay of each feed, feed 2 − feed 1 delay offset and rate against time, colored by source, on the scans where the feeds involved have fringe detections (with `scan_delays`) |
| `bandpass.zarr`, `scan_delays.zarr`, `adhoc.zarr` | the solutions, which `apply` reads (`adhoc.zarr` with `adhoc`) and `bpfit plot` redraws `solution_*.png` and `scan_delays.png` from (with the campaign file's breaks) |

`breaks` writes `break_suggestions/` there, and `sefd` writes `simulated.AN`
(and `simulated_overrides.toml` when `[sefd]` has overrides).

## Configuration reference

The campaign file has a `[defaults]` table, one `[tracks.<name>]` table per
track, and optional `[breaks]` and `[sefd]` tables. A track's keys replace the
default of the same name whole. Paths are relative to the campaign file and may
contain `{track}` and `{label}`. Unknown keys are an error.

Track keys:

| key | meaning |
|---|---|
| `data` | folder of the track's HOPS uvfits, one file per source |
| `antab` | the track's ANTAB file; when the file is missing, the SEFDs are simulated |
| `apriori` | `false` takes the uvfits visibilities as already in Jy and reads no ANTAB file (default `true`); `antab`, `quantization_efficiency`, `tsys` and `tsys_margin_minutes` may then not be given |
| `output` | where solutions, tables and plots go |
| `corrected` | where `apply` writes the corrected uvfits; leave out to write none |
| `export_name` | name of each corrected file, with `{track}` and `{source}` |
| `averaged` | where `apply` writes each corrected file averaged over the band and over `average_seconds` within each scan; leave out to write none |
| `averaged_name` | name of each averaged file, with `{track}` and `{source}` (default `hops_{track}_{source}_bpcal_avg.uvfits`) |
| `average_seconds` | length of the time bins of the averaged files, counted from each scan's first sample; a scan's last bin may be shorter (default 10) |
| `label` | the value of `{label}` in paths (default: the track name) |
| `ref_ant` | the station the bandpass gauge is pinned to (default: the station on the most scans among those without a break) |
| `breaks` | station => hours at which its bandpass is cut, measured from UT midnight before the track's first sample |
| `feed_flags` | station => feed => channels to flag on that feed |
| `station_flags` | station => channels to flag on every feed |
| `scan_flags` | list of `{ stations, scan }`: one station flags all its baselines in the scan, two flag the baseline between them |
| `time_flags` | station => `[first, last]` windows in hours, measured as `breaks` are, in which all its baselines are flagged; a window holding none of the station's samples is an error |
| `skip_sources` | sources left out of the track |
| `apply_only_sources`, `apply_only_scans` | left out of the solve, but corrected with the solved bandpass and exported |
| `scan_delays` | fit a delay per station and scan between two bandpass solves (default `true`) |
| `closure_loss` | how the per-scan fringe detections are combined into station delays and rates (Gustavo's `FringeClosure`): `least_squares` (default), `soft_l1`, `huber`, `cauchy`, `outlier_mixture`, which models each detection as either fit by the stations, with its noise plus a fitted floor, or spread over the search window, weights the ones it judges fit as least squares does, and lists in the log the ones it judges unexplained, or `peak_mixture`, which also reads each detection's peak height to tell noise peaks, which it does not list, from faults |
| `adhoc` | fit a phase and a log-amplitude per station and integration in each scan (Gustavo's `Adhoc`) on the delay-corrected data, before the bandpass solve (default `false`); each scan's mean log-amplitude, weighted by the information the data carry on each gain, stays with the source, so this removes a station's amplitude change within a scan but not one between scans |
| `scan_terms` | station => channel groups over which a phase level and a delay are fit per scan beside its bandpass, for a station whose phase slope restarts at fixed channel blocks and changes from scan to scan; the groups cover the band from channel 1, and a one-channel group's channel is best flagged |
| `quantization_efficiency` | a number, or station => number, for the a-priori amplitude calibration (default 1) |
| `tsys` | how the ANTAB system temperatures are placed on the visibilities: `scan_mean` (default) averages the rows inside each scan, `linear` interpolates between the rows either side of each visibility, and `scan_mean_else_linear` averages where a scan holds a row and interpolates where it holds none; a station's samples given no system temperature are flagged |
| `tsys_margin_minutes` | how far outside each scan the interpolating `tsys` rules look for ANTAB rows; a scan with no row within it on one side gets no system temperature (default 60) |
| `priors` | `{ bandwidth, phase_sigma, logamp_sigma }`: the centers of the hyperpriors on the bandpass's correlation bandwidth along frequency (Hz) and on the size of its phase (rad) and log-amplitude variations |
| `watch_stations` | stations whose baselines get before/after plots |

`[breaks]`, the settings of `bpfit breaks`: `min_shape_deg` (2) and
`min_scatter_percent` (5), the sizes of the change of which a candidate must
reach one to be refit and a suggestion one to be kept; `min_F` (40) and
`alpha` (10⁻³), the refit F a suggestion must reach and the false-alarm rate it
must also pass; `tries` (4), the candidates refit per round;
`min_gap_minutes` (3), the shortest gap between a station's scans a break may
go in.

`[sefd]`, for tracks without ANTAB files: see [Simulated SEFDs](#simulated-sefds).

### Simulated SEFDs

`bpfit sefd` writes an ANTAB file of a-priori SEFDs from ngehtsim's weather,
receiver and dish tables, one value per station, scan and IF, shared by both
feeds. For each scan it follows ngehtsim's thermal model at the scan's
elevations and the IF's center frequency,

    tau  = tau_zenith / sin(el)
    Tb   = T_CMB exp(-tau) + Tatm (1 - exp(-tau))
    Tsys = (T_R + eta_ff Tb + (1 - eta_ff) Tgnd) (1 + sideband_ratio)
    SEFD = 2 k Tsys / A_eff × wind factor

and writes `SEFD exp(tau)`, corrected for the opacity as ANTAB system
temperatures are. The source's own contribution to Tsys is left out, as for a
Tsys measured off source. The file has a DPFU of 1 and a flat gain curve, so
each TSYS value reads as an SEFD in Jy.

The receivers come from exactly one of two keys:

- `array`: a named ngehtsim array, with its sites and its own receiver, dish
  and efficiency settings. Choose the one whose receivers match the year of the
  data.

  | `array` | sites |
  |---|---|
  | `EHT2017` | ALMA, APEX, IRAM, JCMT, LMT, SMA, SMT, SPT |
  | `EHT2018` | `EHT2017` and GLT |
  | `EHT2021` | ALMA, APEX, GLT, IRAM, JCMT, KP, NOEMA, SMA, SMT, SPT |
  | `EHT2022`, `EHT2023` | `EHT2021` and LMT |
  | `ngEHT` | `EHT2023` and BAJA, CNI, GAM, HAY, JELM, KVNYS, KVNPC, LAS, LLA, OVRO |

- `sites`: a list of ngehtsim site names, which take ngehtsim's default
  receiver and dish tables.

ngehtsim drops a named array's settings whenever a site list is given, so
`array` and `sites` cannot be combined; giving both, or neither, is an error.

The other keys:

| key | meaning |
|---|---|
| `stations` | station code in the data => ngehtsim site name, for every station; there is no default table, because ngehtsim's two-letter codes are not the data's. Every site must be in the array or in `sites` |
| `weather` | ngehtsim's weather form (default `"exact"`): `"exact"` takes each site's record for each UT day the track covers, and stops with an error when ngehtsim has no record for that day; `"median"`, `"mean"`, `"good"` and `"bad"` take the month's climatology |
| `T_R_overrides`, `sideband_ratio_overrides`, `D_overrides`, `ap_eff_overrides`, `surf_rms_overrides`, `receiver_configuration_overrides`, `bandwidth_overrides`, `lo_freq_overrides`, `hi_freq_overrides`, `wind_loading_overrides`, `custom_receivers` | ngehtsim's per-station overrides, each a table from site to setting in ngehtsim's format, passed to its `obs_generator` as given and applied on top of the array's or the default settings |

```toml
[sefd]
array = "EHT2018"                        # or: sites = ["ALMA", "SMT", "KP"]
weather = "exact"
stations = { AA = "ALMA", SZ = "SMT" }
T_R_overrides = { SMT = { Band6 = 60.0 } }
sideband_ratio_overrides = { ALMA = { Band6 = 0.0 } }
```

When there are overrides, `bpfit sefd` writes them to
`<output>/simulated_overrides.toml`, which records what the simulated ANTAB
file was made with. Unknown keys and override names are an error, both when the
campaign file is read and in `python/simulate_antab.py`, which also stops when a
site in `stations` is missing from the array or the site list.

The SEFDs take only the row times, baselines, antenna positions, pointing and
IF frequencies of each uvfits file, so only its header, random parameters and
AN and FQ tables are read.

## Julia interface

```julia
using BPFitter
campaign = read_campaign("campaign.toml")
track = prepare_track(campaign["track1"])
write_suggestions("suggestions", track, find_breaks(track; search = campaign.search))
s = solve_track(track)
write_reports(track, s)
export_track(track.cfg, s)
```
