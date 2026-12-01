# Tidy EEG analysis in R with eeguana
Bruno Nicenboim & Kate Stone

<!-- README.md is rendered from README.qmd. Edit README.qmd and render to update README.md -->

# Getting started

For this tutorial, you need to install `eeguana` via `devtools`.
Instructions for installing `eeguana` can be found on the package
website: <https://bruno.nicenboim.me/eeguana/>. The `tidyverse` packages
`dplyr`, `ggplot2`, `readr`, and `stringr` are also needed. `curl` is
used to download the raw EEG data from Zenodo.

The `job` package is handy as it allows you to run long code chunks in
the background while you continue working in the console. `job` is on
CRAN, so it can be installed with `install.packages()`. `lme4` is also
on CRAN and is used in the final stage of the tutorial for the analysis.

``` r

library(dplyr)
library(ggplot2)
library(readr)
library(stringr)
library(curl)
library(eeguana)
library(job)
library(lme4)
library(knitr)

# each subject's files go in data/eeg/sub-<number>/
data_path <- "data/eeg/sub-"
```

The data used in the tutorial come from an experiment manipulating
predictability (high/low cloze) and constraint (strong/weak, as measured
with entropy) of a target word (Stone et al. 2023).
<a href="#tbl-table1" class="quarto-xref">Table 1</a> gives an example
stimulus quartet.

<div id="tbl-table1">

Table 1: Example stimulus from Stone, Nicenboim et al. (2023). The
target word is bolded.

<div class="cell-output-display">

| condition | constraint | cloze | context | critical |
|:--:|:--:|:--:|:---|:---|
| a | strong | high | On Annett’s terrace shone in summer too much sun in order to sit outside. Therefore she bought herself | a.<sub>MASC</sub> large.<sub>MASC</sub> <b>umbrella</b>.<sub>MASC</sub> and … |
| b | strong | low | On Annett’s terrace shone in summer too much sun in order to sit outside. Therefore she bought herself | a.<sub>MASC</sub> large.<sub>MASC</sub> <b>hat</b>.<sub>MASC</sub> and … |
| c | weak | low | Annett likes it really cozy when she finds some time for herself. Therefore she bought herself | a.<sub>MASC</sub> large.<sub>MASC</sub> <b>umbrella</b>.<sub>MASC</sub> and … |
| d | weak | low | Annett likes it really cozy when she finds some time for herself. Therefore she bought herself | a.<sub>MASC</sub> large.<sub>MASC</sub> <b>hat</b>.<sub>MASC</sub> and … |

</div>

</div>

## Loading the data

Download subject 33’s data from the [Zenodo
repository](https://zenodo.org/record/6992085). Why 33? They have nice,
clearly identifiable noise artifacts, unlike many EEG participants. The
following code saves the raw EEG recordings in
[BIDS](https://bids.neuroimaging.io/index.html) format, where each
subject’s data is in its own directory. Edit the paths below and make
directories as per your needs:

``` r

rawdata <- c("https://zenodo.org/records/6992085/files/33.eeg?download=1",
             "https://zenodo.org/records/6992085/files/33.vhdr?download=1",
             "https://zenodo.org/records/6992085/files/33.vmrk?download=1")

sub_dir <- paste0(data_path, 33, "/")

dir.create(sub_dir, recursive = TRUE)

for(r in rawdata){
  curl::curl_download(r, paste0(sub_dir, sub("\\?.*$", "", basename(r))))
}
```

`eeguana` can read file types from most EEG recording software. Today’s
data are stored in the BrainVision format, so there are three files per
participant: `33.vhdr`, `33.vmrk`, and `33.eeg`. The header file
(`33.vhdr`) contains the metadata and links to the other two files, the
marker file (`.vmrk`) contains the triggers and other events in the
samples, and the EEG file (`.eeg`) contains the signals at every sample
for every channel recorded. Loading the header file (`.vhdr`) will
therefore automatically load all files.

For now we will load one subject, but later you can build this into a
loop to load and preprocess all subjects:

``` r

subjects <- 33

# start of every file name of this subject: data/eeg/sub-33/33
sub_path <- paste0(data_path, subjects[1], "/", subjects[1])

filename <- paste0(sub_path, ".vhdr")

dat <- read_vhdr(filename, .recording = subjects[1])
```

An `eeguana` data object is a type of list, called an `eeg_lst`, and has
three tables. There shouldn’t be any need (and it is strongly
discouraged) to edit the tables directly; instead, use the provided
functions.

The `.events` table stores triggers and markers from the recording
software. It can be accessed and manipulated with `events_tbl(dat)`, and
stores information about the artifacts detected.

The `.segments` table is where epoched segments are stored. Segments
will start/end anywhere a boundary is marked in the data, either during
the recording process (e.g., the recording was paused to check some
electrodes), or during preprocessing (e.g., you might be working with a
dataset that has already had breaks or non-relevant conditions/blocks
removed). Any epoching you do during processing will also be reflected
in the `.segments` table and any new variables you create will be stored
here. The function `segments_tbl()` displays only this table.

Finally, the `.signal` table is where the EEG amplitudes for each
electrode are stored. The function `signal_tbl()` displays only this
table, and `eeg_` functions can be used to manipulate it; these
functions might have side effects for the `.segments` and `.events`
tables. The function `channels_tbl()` displays only the channel
information, which is a component of the `.signal` table.

An overview of the data object can be obtained with `dat`:

``` r

dat
## # EEG data:
## 
## # Signal table:
##            .id      .sample           Fp1           Fpz           Fp2
##          <int> <sample_int> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     1            1     -12836.18     -18655.20     -6999.620
##       2:     1            2     -12826.84     -18649.28     -6994.471
##       3:     1            3     -12840.80     -18664.29     -7005.101
##       4:     1            4     -12866.55     -18695.15     -7034.138
##       5:     1            5     -12880.74     -18714.31     -7055.931
##      ---                                                             
## 2836926:     9        74276     -12213.87     -14646.84     -5034.428
## 2836927:     9        74277     -12226.50     -14661.00     -5048.184
## 2836928:     9        74278     -12234.46     -14669.15     -5056.147
## 2836929:     9        74279     -12238.27     -14674.06     -5059.365
## 2836930:     9        74280     -12232.59     -14666.94     -5054.253
##                     F7            F3            Fz            F4            F8
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -14452.79     -14051.32     -7635.767     -6874.017     -1090.067
##       2:     -14437.02     -14045.69     -7630.968     -6868.316     -1083.833
##       3:     -14443.32     -14056.18     -7646.893     -6880.085     -1090.361
##       4:     -14460.28     -14076.55     -7673.559     -6901.418     -1109.671
##       5:     -14466.99     -14087.66     -7690.551     -6913.224     -1118.792
##      ---                                                                      
## 2836926:     -15573.76     -20399.97    -11581.306    -12420.735      1215.119
## 2836927:     -15578.56     -20412.92    -11599.787    -12433.773      1208.425
## 2836928:     -15581.04     -20419.71    -11610.986    -12442.767      1201.621
## 2836929:     -15585.82     -20422.21    -11614.389    -12448.081      1200.021
## 2836930:     -15587.79     -20417.22    -11605.213    -12442.473      1199.469
## # ... and 26 more channels: FC5, FC1, FC2, FC6, M1, T7, C3, Cz, C4, T8, M2, CP5, CP1, CP2, CP6, P7, P3, Pz, P4, P8, POz, O1, Oz, O2, EOGH, EOGV
## # Use print(.max_channels = ...) or options(eeguana.print_max_channels = ...) to see more.
## 
## # Events table:
##         .id       .type .description     .initial       .final .channel
##       <int>      <char>       <char> <sample_int> <sample_int>   <char>
##    1:     1 New Segment                         1            1     <NA>
##    2:     1    Stimulus         s111        64271        64271     <NA>
##    3:     1    Stimulus         s130        66282        66282     <NA>
##    4:     1    Stimulus         s131        67445        67445     <NA>
##    5:     1    Stimulus          s60        69959        69959     <NA>
##   ---                                                                  
## 2080:     8    Stimulus         s133       203764       203764     <NA>
## 2081:     8    Stimulus         s134       204608       204608     <NA>
## 2082:     8    Stimulus         s122       204757       204757     <NA>
## 2083:     8    Stimulus         s102       204780       204780     <NA>
## 2084:     9 New Segment                         1            1     <NA>
## 
## # Segments table:
##      .id .recording segment
##    <int>      <num>   <int>
## 1:     1         33       1
## 2:     2         33       2
## 3:     3         33       3
## 4:     4         33       4
## 5:     5         33       5
## 6:     6         33       6
## 7:     7         33       7
## 8:     8         33       8
## 9:     9         33       9
```

Other useful summary functions:

``` r

summary(dat) 
## # EEG data:
## # Sampling rate: 512 Hz.
## # Size in memory: 757.7 Mb.
## # Total duration: 01:32:20.
## # Summary of segments
##    .recording n_segments n_incomplete
##         <num>      <int>        <int>
## 1:         33          9            0
## # Summary of events
##           .type .description     n
##          <char>       <char> <int>
##  1:      Marker    Impedance     5
##  2: New Segment                  9
##  3:    Stimulus          s10    61
##  4:    Stimulus         s102     1
##  5:    Stimulus          s11    61
##  6:    Stimulus         s111     1
##  7:    Stimulus         s112     1
##  8:    Stimulus          s12    61
##  9:    Stimulus         s121     1
## 10:    Stimulus         s122     1
## 11:    Stimulus          s13    61
## 12:    Stimulus         s130   229
## 13:    Stimulus         s131   229
## 14:    Stimulus         s132   229
## 15:    Stimulus         s133   113
## 16:    Stimulus         s134   113
## 17:    Stimulus         s135     7
## 18:    Stimulus          s14    61
## 19:    Stimulus          s20    48
## 20:    Stimulus          s21    48
## 21:    Stimulus          s22    48
## 22:    Stimulus          s23    48
## 23:    Stimulus          s24    48
## 24:    Stimulus          s30    59
## 25:    Stimulus          s31    59
## 26:    Stimulus          s32    59
## 27:    Stimulus          s33    59
## 28:    Stimulus          s34    59
## 29:    Stimulus          s40    56
## 30:    Stimulus          s41    56
## 31:    Stimulus          s42    56
## 32:    Stimulus          s43    56
## 33:    Stimulus          s44    56
## 34:    Stimulus          s60     5
## 35:    Stimulus          s61     5
## 36:    Stimulus          s62     5
## 37:    Stimulus          s63     5
## 38:    Stimulus          s64     5
##           .type .description     n
##          <char>       <char> <int>
channel_names(dat)
##  [1] "Fp1"  "Fpz"  "Fp2"  "F7"   "F3"   "Fz"   "F4"   "F8"   "FC5"  "FC1" 
## [11] "FC2"  "FC6"  "M1"   "T7"   "C3"   "Cz"   "C4"   "T8"   "M2"   "CP5" 
## [21] "CP1"  "CP2"  "CP6"  "P7"   "P3"   "Pz"   "P4"   "P8"   "POz"  "O1"  
## [31] "Oz"   "O2"   "EOGH" "EOGV"
```

## Viewing the recording

It is always a good idea to look at the data. You can do this via manual
inspection in the data viewer, which opens a separate browser window:

``` r

eeg_browse(dat)
```

<img src="eeg_browse.png" style="width:60.0%;height:70.0%" />

# Pre-processing

## Using any existing pre-processing

Some intervals may be marked as “bad” because someone did some
pre-processing before you, so you can remove them from the data.

Note that `eeguana` uses the style of `dplyr` verbs like `mutate` and
`summarise` for the EEG data (`eeg_mutate` and `eeg_summarise`). These
commands always return an entire `eeg_lst` object so that they can be
piped using `magrittr`’s pipe, `%>%`, or R’s native pipe, `|>`.

``` r

# or whatever the intervals are marked as
dat <- dat |> eeg_events_to_NA(.type == "Bad Interval") 
```

## Downsampling

To increase computational speed, EEG data is commonly downsampled from
its original recording rate. Another reason is that there may be
discrepancies in the original recording rate that need to be fixed
(e.g., the EEG was accidentally recorded using a different experiment’s
parameters). This step could be skipped, however, if computation time is
not an issue. The code below only downsamples recordings made at 1000
Hz; our data were recorded at 512 Hz, so they stay unchanged.

``` r

if(sampling_rate(dat) == 1000){

  dat <- eeg_downsample(dat, .q = 2)

  message("Downsampling to ", sampling_rate(dat), " Hz")
  
}
```

## Relabel channels

You might want to edit channel (electrode) labels, either due to a
mistake, or preference, or differences between labs if conducting
multi-centre studies. You can do this via the `channels_tbl`, which is a
component of the `.signal` table:

``` r

# there are no channels LO2 and IO2, this is just an example:
channels_tbl(dat) <- mutate(channels_tbl(dat),
                            .channel = replace(.channel, 
                                               .channel=="LO2", "EOGH"),
                            .channel = replace(.channel, 
                                               .channel=="IO2", "EOGV"))

channel_names(dat)
##  [1] "Fp1"  "Fpz"  "Fp2"  "F7"   "F3"   "Fz"   "F4"   "F8"   "FC5"  "FC1" 
## [11] "FC2"  "FC6"  "M1"   "T7"   "C3"   "Cz"   "C4"   "T8"   "M2"   "CP5" 
## [21] "CP1"  "CP2"  "CP6"  "P7"   "P3"   "Pz"   "P4"   "P8"   "POz"  "O1"  
## [31] "Oz"   "O2"   "EOGH" "EOGV"
```

It is sometimes the case that the recording software doesn’t include the
online reference channel, to which all other channels were referenced
during recording. But you might need it: for example, in our data, the
right mastoid was used as the online reference, but later we want to
compute a new, offline reference which is the average of the right and
left mastoids. So we can add a channel of zeros for the online reference
here:

``` r

dat <- dat |> eeg_mutate(M1 = channel_dbl(0))
```

## Add channel positions

If channel spatial positions are not contained in the raw data, you can
add them manually. `layout_32_1020` is already an object in `eeguana`,
but you could add your own.

FieldTrip has a [range of standard
layouts](https://www.fieldtriptoolbox.org/template/layout/) which can be
exported as a text file and imported into R as a data frame or tibble.
The data frame can then be added to the channel table as below.

``` r

channels_tbl(dat) <- select(channels_tbl(dat), .channel) |>
  left_join(layout_32_1020)
```

## Signal filtering

For word or sentence processing experiments, a common band pass filter
is 0.01 to 30 Hz (Luck 2005). We apply it here to all channels except
the eye channels. We don’t segment yet, because discontinuities in the
signal create artifacts at the edges of a segment. The default is a
finite impulse response (FIR) filter, but you can change it to various
methods of infinite impulse response (IIR) filtering, including the
Butterworth filter. `eeguana` also has options for high or low pass-only
filters (`eeg_filt_low_pass`, `eeg_filt_high_pass`). Luck (2005) has a
thorough chapter (Ch. 5) on filtering.

``` r

dat_filt <- eeg_filt_band_pass(dat, .freq = c(.01, 30))
```

Inspect the data after filtering:

``` r

eeg_browse(dat_filt)
```

## Re-referencing

It is typical to compute a new, average reference for the offline data,
because the online reference is often only a single electrode, which can
bias the data depending on its location. Here we use the typical
reference of the average of the left and right mastoid electrodes
(excluding the eye electrodes):

``` r

dat_filt <- dat_filt |>
  eeg_rereference(-EOGH, -EOGV, .ref = c("M1", "M2"))
```

## Removing eye artifacts with independent component analysis (ICA)

There are various ways to remove or correct artifacts caused by eye
blinks and movements in EEG data; here we use ICA (Hyvärinen and Oja
2000). We want to apply ICA to as much data as possible, but to
“representative” data, i.e., to reading of the experimental stimuli
rather than reading of the instructions or taking a break. For the same
reason, we want to ignore the artifacts that we are sure do not
represent brain activity because they have extreme amplitudes.

First we cut the data into segments that reflect whole sentences using
`eeg_segment()`. We use the experimental sentence beginning `s131` and
end `s132` triggers, meaning that everything else is excluded.

Optional: Mark large artifacts with `eeg_artif_minmax()`: the definition
of a large artifact here is a peak-to-peak difference of more than 200
microvolts within a 200 ms time window. Optional because some people
have very large amplitude blinks and marking these as artifacts may
actually impede ICA.

``` r

dat_s <- eeg_segment(dat_filt, 
                        .description == "s131", 
                        .end = .description == "s132") |>
  # optional:
  eeg_artif_minmax(-EOGH, -EOGV, -M1, -M2,
                   .threshold = 200,
                   .window = 200,
                   .unit = "ms")
```

Now we can run ICA, excluding the eye and reference electrodes, and
ignoring the artifacts (artifacts are ignored by default). Setting a
seed means you’ll get the same component IDs each time you run it. If
the ICA fails, try a different seed.

You might consider saving an intermediate file at this point, especially
if the datasets are large and ICA takes a long time.

``` r

set.seed(123)

dat_ica <- dat_s |>
  eeg_ica(-EOGH, -EOGV, -M1, -M2, .method = adapt_fast_ICA, 
          .ignore = .type == "artifact",
          # this is to speed up the ICA for this tutorial, 
          # but don't use it for real analysis:
          .config = list(maxiter = 50, eps = 1e-3))

# save the file
saveRDS(dat_ica, paste0(sub_path, "_ica.rds"))

# if the ICA takes too long, you can load this pre-prepared file:
# dat_ica <- readRDS(paste0(sub_path, "_ica.rds"))
```

We can manually inspect the ICA components with the code below. The
Swartz Center for Computational Neuroscience (SCCN) has a [good
guide](https://labeling.ucsd.edu/tutorial/labels) to manually
identifying different components.

``` r

dat_ica |> plot_components()
```

![](README_files/figure-commonmark/plot_ica-1.png)

We can also look at the correlation with the eye channels. Note that
there are values for both the vertical (EOGV) and horizontal (EOGH)
electrodes, placed under and to the right of the right eye,
respectively:

``` r

head(eeg_ica_summary_tbl(dat_ica) |> arrange(desc(cor)))
##    .recording    EOG   .ICA       cor          var
##         <num> <char> <char>     <num>        <num>
## 1:         33   EOGV   ICA4 0.8011520 9.172472e-04
## 2:         33   EOGH   ICA6 0.4564662 2.669079e-03
## 3:         33   EOGV   ICA9 0.3019482 4.173098e-04
## 4:         33   EOGV  ICA21 0.2555611 8.431818e-05
## 5:         33   EOGV  ICA28 0.1771737 3.775499e-03
## 6:         33   EOGV  ICA18 0.1632097 1.753928e-04
```

It might be unclear from the above which component, if any, reflects eye
artifact. So we can look more closely at the components that are likely
to be related to eye movements using the data viewer (opens in a web
browser):

``` r

to_remove <- eeg_browse(dat_ica)
```

<img src="ica_browse.png" style="width:60.0%;height:80.0%" />

The clearest eye component is ICA3, which corresponds with the highest
correlated component in the summary table above, so remove just that
one.

``` r

dat_icaed <- dat_ica |>
  # eeg_ica_keep(-to_remove$`1`[1]) |>
  eeg_ica_keep(-ICA3) |>
  as_eeg_lst()

# log the component(s) removed
write_csv(
  data.frame(removed_components = "ICA3"), 
  paste0(sub_path, "_ica_removed.csv")
  )
```

Visually inspect the data to see that eye movement correction has
adequately cleaned the data. If not, it may be necessary to re-inspect
the data and see if another component might also reflect eye movement.
It sometimes also happens that none of the components do a good job of
correcting eye movement and it is not a good idea to just keep removing
components. If eye artifact is not adequately corrected with ICA, you
can hope that the next step (artifact rejection) removes the affected
segments, or consider excluding the participant.

``` r

eeg_browse(dat_icaed)
```

## Epoching

Before we do the final artifact rejection step, we can cut down the data
to the words of the critical region, which includes the target word.
These words are indicated by the triggers `s10` to `s44`: the first
digit (1 to 4) indicates one of the four conditions, and the second
digit (0 to 4) the position of the word in the critical region. The
`.lim` argument defines the size of the epoch; in our case, 200 ms
before stimulus onset to 1000 ms after onset. (By default, the unit is
seconds.) We keep a pre-stimulus period because this is later used as a
baseline.

We can also use `dplyr`-like verbs to give the epochs more meaningful
labels.

Each time we segment, `eeg_segment()` copies the type and description of
the event that starts each segment into the `.segments` table, as the
columns `type` and `description`. Because we already segmented the data
once before the ICA, these columns hold the sentence trigger (`s131`),
and the triggers of this second segmentation are stored as `i.type` and
`i.description` instead.

``` r

dat_seg <- dat_icaed |>
  eeg_segment(
    .description %in% c("s10","s11","s12","s13","s14",
                        "s20","s21","s22","s23","s24",
                        "s30","s31","s32","s33","s34",
                        "s40","s41","s42","s43","s44"), 
    .lim = c(-0.2, 1)) |>
  eeg_mutate(condition = case_when(
    i.description %in% c("s10","s11","s12","s13","s14") ~ "a",
    i.description %in% c("s20","s21","s22","s23","s24") ~ "b",
    i.description %in% c("s30","s31","s32","s33","s34") ~ "c",
    i.description %in% c("s40","s41","s42","s43","s44") ~ "d"
  ))
```

## Artifact rejection

Now we clean any remaining artifacts out of the target epochs. You can
do this via manual inspection in the data viewer, or automatise it using
the `eeg_artif_minmax()` and `eeg_artif_step()` functions. See [the
artifact detection
vignette](https://bruno.nicenboim.me/eeguana/articles/artifacts.html)
for more information on how these functions work.

``` r

# mark artifacts
dat_art <- dat_seg |>
  eeg_artif_minmax(-EOGH, -EOGV, -M1, -M2, .threshold = 150, .window = 150, .unit = "ms") |> 
  eeg_artif_step(-EOGH, -EOGV, -M1, -M2, .threshold = 100, .window = 150, .unit = "ms") 

# extract the IDs of the segments with artifacts
bad <- filter(events_tbl(dat_art), .type == "artifact") |>
  pull(.id) |>
  unique()

affected_conds <- filter(segments_tbl(dat_art), .id %in% bad) |>
  pull(condition)

# set every channel of a segment with an artifact to NA
dat_clean <- dat_art |>
  eeg_events_to_NA(.type == "artifact", .entire_seg = TRUE, .n_chs = 1, .drop_events = TRUE)

# save the rejected segment IDs (good for reproducibility and reporting proportion of data excluded)
write_csv(data.frame(rejected_segs = bad, cond = affected_conds), 
          paste0(sub_path, "_rejected_segs.csv"))
```

One last check to make sure the file is nice and clean:

``` r

eeg_browse(dat_clean)
```

## Baseline correction

Finally, we correct the post-stimulus signal using the average of the
pre-stimulus baseline. The lower limit of -199 ms is used here instead
of -200 ms as sometimes the edge value of the epoch is cut off:

``` r

dat_clean <- eeg_baseline(dat_clean, .lim = -199, .unit = "ms")
```

## Save the file

The fully pre-processed file can now be saved:

``` r

saveRDS(dat_clean, paste0(sub_path, "_clean.rds"))
```

# Computing and visualising the ERP

With some `ggplot()` skills, we can create customised plots. `ggplot()`
is overloaded to work on an `eeg_lst` by first downsampling the signal
when necessary, and converting it to a long-format data frame that is
fed into `ggplot()`. This object can then be customised. Notice that the
channel or component names are in a `.key` column, their amplitude is in
a `.value` column, and the samples are replaced by a `.time` column in
seconds.

Underlying this is the data frame that ggplot uses. The code below shows
the first few rows of the data frame for the first three segments:

``` r

# ggplot uses a table that looks like this:
dat_clean |> 
  eeg_filter(.id %in% 1:3) |>
  as.data.frame() |> 
  head()
##        .time .id .key    .value .recording segment     type description
## 1 -0.1992188   1  Fp1 -2.706891         33       1 Stimulus        s131
## 2 -0.1972656   1  Fp1 -2.560657         33       1 Stimulus        s131
## 3 -0.1953125   1  Fp1 -2.273323         33       1 Stimulus        s131
## 4 -0.1933594   1  Fp1 -1.929107         33       1 Stimulus        s131
## 5 -0.1914062   1  Fp1 -1.594554         33       1 Stimulus        s131
## 6 -0.1894531   1  Fp1 -1.307343         33       1 Stimulus        s131
##     i.type i.description condition
## 1 Stimulus           s20         b
## 2 Stimulus           s20         b
## 3 Stimulus           s20         b
## 4 Stimulus           s20         b
## 5 Stimulus           s20         b
## 6 Stimulus           s20         b
```

Here we plot the raw data directly:

``` r

# plot by electrode:
dat_clean |>
  eeg_select(Cz, CP1, CP2, P3, Pz, P4) |>
  ggplot(aes(x = .time, y = .value)) +
  geom_line(alpha = .1, aes(group = .id, color = condition)) +
  stat_summary(
    fun = "mean", geom = "line", alpha = 1, linewidth = 1.5,
    aes(color = condition)
  ) +
  facet_wrap(~.key) +
  scale_x_continuous(breaks = c(0, .5, 1), labels = c(0, .5, 1)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = .17, linetype = "dotted") +
  theme(legend.position = "bottom")
```

![](README_files/figure-commonmark/plot_raw-1.png)

We can investigate the signal by averaging the channels of the occipital
and parietal lobes using `eeg_transmute()`, and the special function,
`chs_mean()`, a wrapper for `rowMeans()`, which takes as arguments the
relevant channels and whether missing values should be omitted from the
calculations.

``` r
dat_clean |>
  eeg_transmute(
    Frontal = chs_mean(across(starts_with("F")), na.rm = TRUE), 
    Parietal = chs_mean(across(starts_with("P")), na.rm = TRUE) 
  ) |>
  ggplot(aes(x = .time, y = .value)) +
  geom_line(alpha = .1, aes(group = .id, color = condition)) +
  stat_summary(
    fun = "mean", geom = "line", alpha = 1, linewidth = 1,
    aes(color = condition)
  ) +
  scale_x_continuous(breaks = seq(0, 1, .25), labels = seq(0, 1, .25)) +
  facet_wrap(~.key) +
  theme(legend.position = "bottom")
```

![](README_files/figure-commonmark/plot_raw_regions-1.png)

We can also calculate the ERPs and then plot them in their layout (and
we’ll add the same theme that plot uses for `eeg_lst`s):

``` r

erps <- dat_clean |>
  eeg_group_by(.sample, condition) |>
  eeg_summarize(across_ch(mean, na.rm = TRUE))
  
erps_plot <- erps |>
  ggplot(aes(x = .time, y = .value)) +
  geom_line(aes(color = condition)) +
  facet_wrap(~.key) +
  theme(legend.position = "bottom") +
  ggtitle("ERPs by condition") +
  scale_x_continuous(breaks = c(0, .5, 1), labels = c(0, .5, 1)) +
  scale_y_continuous(breaks = c(25, 0, -25), labels = c(25, 0, -25)) +
  theme_eeguana() +
  theme(axis.text = element_text(size = 6),
        legend.position = "bottom")

erps_plot |> plot_in_layout()
```

![](README_files/figure-commonmark/plot_inlayout-1.png)

Another possibility is to create a topographic plot, by first extracting
segments that include only the N400 window, creating a table with
interpolated amplitudes and using the `plot_topo()`.

``` r

dat_clean |>
  eeg_filter(condition %in% c("a","b","c","d")) |>
  eeg_filter(between(as_time(.sample, .unit = "s"), .3, .5)) |>
  eeg_group_by(condition) |>
  eeg_summarize(across_ch(mean, na.rm = TRUE)) |>
  plot_topo() +
  annotate_head(size = .7) +
  geom_contour() +
  annotate_electrodes(colour = "black") +
  facet_grid(~condition)
```

![](README_files/figure-commonmark/plot_topo-1.png)

For more specialised plots or analyses, it might be necessary to extract
the data in long data frame format first.

``` r

dat_clean <- readRDS(paste0(sub_path, "_clean.rds"))


df_avg <- dat_clean |>
  # calculate average amplitude over the N400 region
  eeg_transmute(posterior = chs_mean(Cz, CP1, CP2, P3, Pz, P4, na.rm = TRUE)) |>
  as_tibble() |>
  # average amplitude across trials
  group_by(.time, .key, i.description, condition) |>
  summarise(amplitude = mean(.value, na.rm = TRUE))

head(df_avg)
## # A tibble: 6 × 5
## # Groups:   .time, .key, i.description [6]
##    .time .key      i.description condition amplitude
##    <dbl> <chr>     <chr>         <chr>         <dbl>
## 1 -0.199 posterior s10           a             0.300
## 2 -0.199 posterior s11           a             1.09 
## 3 -0.199 posterior s12           a            -1.94 
## 4 -0.199 posterior s13           a            -1.21 
## 5 -0.199 posterior s14           a             0.436
## 6 -0.199 posterior s20           b            -0.229
```

Then we can use the dataframe with `ggplot()`:

``` r

df_avg |>
  filter(i.description %in% c("s13","s23","s33","s43")) |>
  ggplot(aes(.time, amplitude)) +
  geom_line(aes(colour = condition), linewidth = 1) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  # set lower and upper y-axis limits - negative is typically plotted up:
  ylim(11, -11) +
  # add axis labels
  ylab(expression(paste("Amplitude (", mu, "V)"))) +
  xlab("Time (s)") +
  # some aesthetic things
  theme_light() +
  theme(panel.background = element_blank(),
        panel.grid = element_blank(),
        panel.border = element_blank(),
        panel.spacing = unit(2, "lines"),
        legend.position = "bottom",
        strip.text = element_text(size = 12)
  )
```

![](README_files/figure-commonmark/plot_mean-1.png)

To compute grand average ERPs over multiple participants, you should
first save a file of plotting data per participant, to adhere to the
BIDS guidelines. These can then be loaded in a loop and a grand average
computed. Alternatively, to avoid creating an extra file, you could load
the clean EEG `.rds` files in a loop and create plotting data
iteratively. Or, load and bind all the `.rds` files together into one
large `eeg_lst` object using `eeg_bind()`. However, either of these
options could be computationally heavy depending on the size of your
files.

One thing to consider at this step is the level of averaging you want to
do. Below we average over the N400 scalp region of interest
(centro-posterior electrodes), but not over trials, because this allows
computation of more precise confidence intervals when computing the
grand average.

``` r

df_region_avg <- dat_clean |>
  eeg_transmute(posterior = chs_mean(Cz, CP1, CP2, P3, Pz, P4, na.rm = TRUE)) |>
  as_tibble() 

write_csv(df_region_avg, paste0(sub_path, "_plottingdata.csv"))
```

# Creating analysis data

As for the plotting data, to adhere to BIDS, the first step is to
compute a file of ERP data per participant. These separate files are
read in later in a loop. Contrary to the plotting data above, here we
compute one average EEG amplitude value per trial for the whole N400
time window (300-500 ms), rather than extract EEG amplitude at every
time point. This is a common way of analysing the N400, but there are
other methods.

``` r

cleanfile <- paste0(sub_path, "_clean.rds")

dat_clean <- readRDS(cleanfile)

df_N400 <- dat_clean |>
  eeg_transmute(posterior = chs_mean(Cz, CP1, CP2, P3, Pz, P4, POz, na.rm = TRUE)) |>
  as_tibble() |>
  subset(between(.time, .3, .5)) |>
  group_by(.recording, segment, condition, i.description) |>
  summarise(mean_amplitude = mean(.value, na.rm = TRUE)) |>
  arrange(.recording, segment, condition)

write_csv(df_N400, paste0(sub_path, "_n400data.csv"))
```

# Statistical analysis

An analysis can be carried out using your preferred method. Here we use
a linear mixed effects model from `lme4`:

``` r

m1 <- lmer(mean_amplitude ~ condition +
             (condition | segment),
           data = filter(data_n400, i.description %in% c("s13", "s23", "s33", "s43")))

summary(m1)
```

Normally we would do the analysis on more than one subject, so to see
the above in a semi-automated pre-processing loop, see the tutorial
[here](preprocessing_loop.md).

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-hyvarinenIndependentComponentAnalysis2000"
class="csl-entry">

Hyvärinen, A., and E. Oja. 2000. “Independent Component Analysis:
Algorithms and Applications.” *Neural Networks* 13 (4): 411–30.
<https://doi.org/10.1016/S0893-6080(00)00026-5>.

</div>

<div id="ref-luck2005a" class="csl-entry">

Luck, Steven J. 2005. *An Introduction to the Event-Related Potential
Technique*. MIT Press.

</div>

<div id="ref-stoneUnderstandingEffectsConstraint2023" class="csl-entry">

Stone, Kate, Bruno Nicenboim, Shravan Vasishth, and Frank Rösler. 2023.
“Understanding the Effects of Constraint and Predictability in ERP.”
*Neurobiology of Language* 4 (2): 221–56.
<https://doi.org/10.1162/nol_a_00094>.

</div>

</div>
