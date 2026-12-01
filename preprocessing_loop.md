# Pre-processing several subjects in a loop
Bruno Nicenboim & Kate Stone

# Getting started

In the [main tutorial](README.md), we pre-processed the data of one
subject step by step. Here we apply the same steps to several subjects.
We assume that you have already worked through the main tutorial, so we
don’t explain the individual steps again.

We can’t do everything in a single loop, because we choose the ICA
components to remove by looking at them. We therefore split the work
into four stages:

1.  A loop that downloads the raw data of each subject.
2.  A loop that pre-processes the data of each subject, runs ICA, and
    saves the result.
3.  A step to inspect the saved ICA of each subject and select the
    components to remove in the data viewer.
4.  A loop that removes those components, epochs and cleans the data,
    and binds all the subjects together into one `eeg_lst`.

At the end, we fit a linear mixed effects model to the data of all the
subjects.

``` r

library(dplyr)
library(readr)
library(tidyr)
library(stringr)
library(curl)
library(eeguana)
library(lme4)

# each subject's files go in data/eeg/sub-<number>/
data_path <- "data/eeg/sub-"
```

We use subjects 10 and 33 as an example. Add the other subjects of the
[Zenodo repository](https://zenodo.org/record/6992085) to this vector as
needed:

``` r

subjects <- c(10, 33)
```

# Downloading the data

We save the three BrainVision files of each subject in the subject’s own
directory, as in the main tutorial. The loop skips the files that are
already there, so we can run it again after adding subjects, or after a
download fails.

``` r

for(s in subjects){

  sub_dir <- paste0(data_path, s, "/")

  dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)

  for(ext in c(".eeg", ".vhdr", ".vmrk")){

    rawfile <- paste0(sub_dir, s, ext)

    if(file.exists(rawfile)) next

    curl::curl_download(
      paste0("https://zenodo.org/records/6992085/files/", s, ext, "?download=1"),
      rawfile)
  }
}
```

# From the raw data to ICA

ICA is the slowest step, so we save its output for each subject in a
file called `_ica.rds`. If the file already exists, the loop skips that
subject. We can then stop the loop and restart it later, or add new
subjects, without repeating the work that is already done.

At the end of each iteration, we remove the large objects so that the
memory doesn’t fill up with the data of the previous subjects.

``` r

for(s in subjects){

  # start of every file name of this subject: data/eeg/sub-33/33
  sub_path <- paste0(data_path, s, "/", s)

  icafile <- paste0(sub_path, "_ica.rds")

  # skip the subjects that already have an ICA file
  if(file.exists(icafile)) next

  dat <- read_vhdr(paste0(sub_path, ".vhdr"), .recording = s) |>
    eeg_events_to_NA(.type == "Bad Interval")


  channels_tbl(dat) <- select(channels_tbl(dat), .channel) |>
    left_join(layout_32_1020)

  dat_filt <- dat |>
    eeg_filt_band_pass(-EOGH, -EOGV, .freq = c(.01, 30)) |>
    eeg_rereference(-EOGH, -EOGV, .ref = c("M1", "M2"))

  dat_s <- eeg_segment(dat_filt,
                       .description == "s131",
                       .end = .description == "s132") |>
    # optional:
    eeg_artif_minmax(-EOGH, -EOGV, -M1, -M2,
                     .threshold = 200,
                     .window = 200,
                     .unit = "ms")

  set.seed(123)

  dat_ica <- dat_s |>
    eeg_ica(-EOGH, -EOGV, -M1, -M2, .method = adapt_fast_ICA,
             .config = list(maxiter = 50, eps = 1e-3),
             .ignore = .type == "artifact")

  saveRDS(dat_ica, icafile)

  # free memory before the next subject
  rm(dat, dat_filt, dat_s, dat_ica)
  gc()
}
```

# Choosing the components to remove

We now inspect the saved ICA of each subject in the data viewer. For
each component, `eeg_browse()` shows its activation next to the EOG
channels, and its topography, labeled with the proportion of the
variance that it explains and its correlation with the EOG channels.

We don’t need to write down our decisions by hand, because
`eeg_browse()` returns the components that we select in the data viewer.
It returns a list with one element per recording, and each of our files
contains one recording, so we take the first element. The loop below
opens the data viewer for one subject at a time, and continues with the
next subject when we close it.

We collect the selections in a named list with one entry per subject,
and we save the list so that we don’t have to repeat the inspection in a
new R session.

``` r

comps_to_remove <- list()

for(s in subjects){

  sub_path <- paste0(data_path, s, "/", s)

  dat_ica <- readRDS(paste0(sub_path, "_ica.rds"))

  comps_to_remove[[as.character(s)]] <- eeg_browse(dat_ica)[[1]]
}

saveRDS(comps_to_remove, "data/eeg/comps_to_remove.rds")
```

# From ICA to the clean epochs

For each subject, we load the saved ICA and remove the chosen components
with `eeg_ica_keep()`. Then `as_eeg_lst()` drops the ICA information
(the mixing matrices) and returns a regular `eeg_lst`. From there on,
the steps are the same as in the main tutorial: epoching, artifact
rejection, and baseline correction.

We store the clean data of each subject in a list, and at the end we
bind the whole list into one `eeg_lst` with `eeg_bind()`. Because we
bind after epoching, the combined object only holds the short epochs
around the critical words, and it is much smaller than the raw
recordings.

``` r
# only needed in a new R session
comps_to_remove <- readRDS("data/eeg/comps_to_remove.rds")

dat_list <- list()

for(s in subjects){

  sub_path <- paste0(data_path, s, "/", s)

  comps <- comps_to_remove[[as.character(s)]]

  dat_ica <- readRDS(paste0(sub_path, "_ica_fit.rds"))

  if(length(comps) > 0){
    dat_ica <- dat_ica |> eeg_ica_keep(-all_of(comps))
  }

  dat_icaed <- as_eeg_lst(dat_ica)

  # log the component(s) removed
  write_csv(data.frame(removed_components = comps),
            paste0(sub_path, "_ica_removed.csv"))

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

  # save the rejected segment IDs
  write_csv(data.frame(rejected_segs = bad, cond = affected_conds),
            paste0(sub_path, "_rejected_segs.csv"))

  # set every channel of a segment with an artifact to NA
  dat_clean <- dat_art |>
    eeg_events_to_NA(.type == "artifact", .entire_seg = TRUE, .n_chs = 1, .drop_events = TRUE) |>
    eeg_baseline(.lim = -199, .unit = "ms")

  saveRDS(dat_clean, paste0(sub_path, "_clean.rds"))

  dat_list[[as.character(s)]] <- dat_clean
}
```

`eeg_bind()` accepts a list of `eeg_lst` objects. It warns us if the
channel information differs between subjects, e.g., if one subject was
recorded with a different layout.

*Note*: If you have a lot of subjects, binding them all together may
result in an object that is too large to manage in R. In that case, you
might consider extracting the necessary data from individual subjects
and combining it in a dataframe.

``` r

dat_all <- eeg_bind(dat_list)

saveRDS(dat_all, "data/eeg/all_clean.rds")

dat_all
```

The recording of each segment is in the `.recording` column of the
segments table, so we can use `dat_all` in the same way as `dat_clean`
in the main tutorial. For example, we can compute the grand average ERPs
by condition:

``` r

erps <- dat_all |>
  eeg_group_by(.sample, condition) |>
  eeg_summarize(across_ch(mean, na.rm = TRUE))
```

# Analysis

As in the main tutorial, we compute one average EEG amplitude value per
trial for the whole N400 time window (300-500 ms), averaging over the
centro-posterior electrodes. Because `dat_all` contains all the
subjects, we get the group analysis dataframe in one step, and the
`.recording` column identifies the subject:

``` r

data_n400 <- dat_all |>
  eeg_transmute(posterior = chs_mean(Cz, CP1, CP2, P3, Pz, P4, POz, na.rm = TRUE)) |>
  as_tibble() |>
  subset(between(.time, .3, .5)) |>
  group_by(.recording, segment, condition, i.description) |>
  summarise(mean_amplitude = mean(.value, na.rm = TRUE)) |>
  arrange(.recording, segment, condition)

write_csv(data_n400, "data/eeg/all_n400data.csv")
```

We then fit the same linear mixed effects model as in the main tutorial
with `lme4`. The by-subject adjustments (`condition | .recording`) can
only be estimated with many subjects, so the model below needs more than
the two subjects of our example.

``` r

m1 <- lmer(mean_amplitude ~ condition +
             (condition | .recording) 
             #+ 
             #(condition | segment)
             ,
           data = data_n400)

summary(m1)
```

# Analysis with the log probability of each word

The conditions of the experiment divide the target nouns into four
groups. Instead of the conditions, we can use a continuous predictor:
how predictable each word is given the words before it. We estimate this
with a language model, using the
[`pangoling`](https://docs.ropensci.org/pangoling/) package, which
returns the log probability of each word given its preceding context.
With this predictor, we can analyze the five words of the critical
region, and we are no longer restricted to the noun.

## Log probabilities with pangoling

`pangoling` gives access to the language models of [Hugging
Face](https://huggingface.co/models) from R. A causal language model,
such as GPT-2, reads a text from left to right and assigns a probability
to every possible next word. `causal_words_pred()` returns the logarithm
of the probability that the model assigns to each word of our stimuli,
given the words before it. A word that the model expects has a log
probability close to zero, and an unexpected word has a very negative
one.

### The stimuli

The file `experimental_stimuli.tsv` contains all the items in their four
conditions. We keep the columns that identify a stimulus and the columns
with its text:

``` r

stimuli <- read_tsv("experimental_stimuli.tsv") |>
  select(item, condition = cond_label, context:continuation)

glimpse(stimuli)
## Rows: 896
## Columns: 10
## $ item         <dbl> 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 5, 5, 5, 5, 6, 6, 6, …
## $ condition    <chr> "a", "b", "c", "d", "a", "b", "c", "d", "a", "b", "c", "d…
## $ context      <chr> "Auf_Annetts_Terrasse schien im_Sommer zu_viel_Sonne, um …
## $ sentence     <chr> "Daher kaufte sie", "Daher kaufte sie", "Daher kaufte sie…
## $ pre_critical <chr> "sich", "sich", "sich", "sich", "in", "in", "in", "in", "…
## $ determiner   <chr> "einen", "einen", "einen", "einen", "ein", "ein", "ein", …
## $ adj          <chr> "großen", "großen", "großen", "großen", "bekanntes", "bek…
## $ noun         <chr> "Schirm", "Hut", "Schirm", "Hut", "Geschäft,", "Center,",…
## $ post_noun    <chr> "und", "und", "und", "und", "um", "um", "um", "um", "komb…
## $ continuation <chr> "eine Liege.", "einen Schirm.", "eine Liege.", "einen Sch…
```

Each row is one stimulus, and its text is divided into eight columns:
the context sentence, the beginning of the target sentence, the five
words of the critical region (`pre_critical`, `determiner`, `adj`,
`noun`, and `post_noun`), and the continuation.

### One row per word

`causal_words_pred()` takes a vector of words and a vector (`by`) that
indicates which text each word belongs to, so we need one row per word.
We first stack the eight parts of each stimulus with `pivot_longer()`.
The new column `region` tells us which part each row comes from. A few
stimuli have no continuation, and `values_drop_na = TRUE` removes those
empty rows.

``` r

stimuli_long <- stimuli |>
  pivot_longer(context:continuation,
               names_to = "region",
               values_to = "word",
               values_drop_na = TRUE)

stimuli_long
## # A tibble: 7,163 × 4
##     item condition region       word                                            
##    <dbl> <chr>     <chr>        <chr>                                           
##  1     1 a         context      Auf_Annetts_Terrasse schien im_Sommer zu_viel_S…
##  2     1 a         sentence     Daher kaufte sie                                
##  3     1 a         pre_critical sich                                            
##  4     1 a         determiner   einen                                           
##  5     1 a         adj          großen                                          
##  6     1 a         noun         Schirm                                          
##  7     1 a         post_noun    und                                             
##  8     1 a         continuation eine Liege.                                     
##  9     1 b         context      Auf_Annetts_Terrasse schien im_Sommer zu_viel_S…
## 10     1 b         sentence     Daher kaufte sie                                
## # ℹ 7,153 more rows
```

The context, the beginning of the sentence, and the continuation still
have several words in one row. In the context, an underscore joins the
words that appeared together on the screen. We replace the underscores
with spaces, remove any repeated spaces with `str_squish()`, and then
split the text at the spaces, which gives us one row per word. These are
the words of the first stimulus:

``` r

words <- stimuli_long |>
  mutate(word = str_replace_all(word, "_", " "),
         word = str_squish(word)) |>
  separate_longer_delim(word, delim = " ")

words |>
  filter(item == 1, condition == "a") |>
  print(n = Inf)
## # A tibble: 25 × 4
##     item condition region       word    
##    <dbl> <chr>     <chr>        <chr>   
##  1     1 a         context      Auf     
##  2     1 a         context      Annetts 
##  3     1 a         context      Terrasse
##  4     1 a         context      schien  
##  5     1 a         context      im      
##  6     1 a         context      Sommer  
##  7     1 a         context      zu      
##  8     1 a         context      viel    
##  9     1 a         context      Sonne,  
## 10     1 a         context      um      
## 11     1 a         context      noch    
## 12     1 a         context      draußen 
## 13     1 a         context      sitzen  
## 14     1 a         context      zu      
## 15     1 a         context      können. 
## 16     1 a         sentence     Daher   
## 17     1 a         sentence     kaufte  
## 18     1 a         sentence     sie     
## 19     1 a         pre_critical sich    
## 20     1 a         determiner   einen   
## 21     1 a         adj          großen  
## 22     1 a         noun         Schirm  
## 23     1 a         post_noun    und     
## 24     1 a         continuation eine    
## 25     1 a         continuation Liege.
```

### Computing the log probabilities

The stimuli are in German, so we use a German GPT-2 model,
[`dbmdz/german-gpt2`](https://huggingface.co/dbmdz/german-gpt2).
`pangoling` downloads the model the first time that we use it. The model
needs the whole stimulus to compute the log probability of a word,
because each word is conditioned on all the words before it, including
the context sentence. We therefore pass all the words to
`causal_words_pred()`, and afterwards we keep only the five words of the
critical region. We number their positions from 0 to 4, as in the second
digit of the triggers.

``` r

library(pangoling)

regions <- c("pre_critical", "determiner", "adj", "noun", "post_noun")

words |>
  mutate(lp = causal_words_pred(word,
                                by = paste(item, condition),
                                model = "dbmdz/german-gpt2")) |>
  filter(region %in% regions) |>
  mutate(position = match(region, regions) - 1) |>
  write_csv("stimuli_lp.csv")
```

We run this chunk only once, and in a new R session (after creating
`words` there), for two reasons. First, computing the log probabilities
of all the stimuli takes about half an hour on a laptop. Second,
`pangoling` runs the language models in Python (`install_py_pangoling()`
installs the Python packages that it needs), and `eeguana` also uses
Python, with a different set of packages. An R session can only work
with one Python installation, so `causal_words_pred()` fails if
`eeguana` is already loaded.

From here on, we only need the file that the chunk saved:

``` r

lp_critical <- read_csv("stimuli_lp.csv")
```

Each row is one word of the critical region of one stimulus, and the
column `lp` contains the natural logarithm of its probability. These are
the rows of the first item in the conditions a and b, which differ in
the noun:

``` r

lp_critical |>
  filter(item == 1, condition %in% c("a", "b"))
## # A tibble: 10 × 6
##     item condition region       word       lp position
##    <dbl> <chr>     <chr>        <chr>   <dbl>    <dbl>
##  1     1 a         pre_critical sich   -1.33         0
##  2     1 a         determiner   einen  -1.81         1
##  3     1 a         adj          großen -4.12         2
##  4     1 a         noun         Schirm -5.14         3
##  5     1 a         post_noun    und    -1.37         4
##  6     1 b         pre_critical sich   -1.33         0
##  7     1 b         determiner   einen  -1.81         1
##  8     1 b         adj          großen -4.12         2
##  9     1 b         noun         Hut    -5.61         3
## 10     1 b         post_noun    und    -0.915        4
```

The words before the noun are the same in both conditions, and they have
the same log probability. The model gives a higher log probability to
the noun of condition a, which is the noun that the participants of the
cloze test also produced more often.

## Finding the words of each epoch

The triggers in the EEG recording only tell us the condition and the
position of each word in the critical region. They don’t tell us which
item was presented. The items are in the log files of the experiment,
which are in the same Zenodo repository as the EEG data, with one file
per subject:

``` r

logs_zip <- "data/eeg/opensesame_logs.zip"

if(!file.exists(logs_zip)){

  curl::curl_download(
    "https://zenodo.org/records/6992085/files/opensesame_logs.zip?download=1",
    logs_zip)

  # creates data/eeg/opensesame_logs/subject-<number>.csv
  unzip(logs_zip, exdir = "data/eeg")
}
```

Each log file has one row per trial, in the order of presentation. After
removing the practice trials, we number the trials and keep the item and
the condition. The logs code the conditions as 0 to 3, so we convert
them to the letters that we used for the EEG data.

``` r

trials <- list()

for(s in subjects){

  trials[[as.character(s)]] <-
    read_csv(paste0("data/eeg/opensesame_logs/subject-", s, ".csv")) |>
    filter(practice == "n") |>
    transmute(.recording = s,
              trial = row_number(),
              item,
              condition = letters[cond + 1])
}

trials <- bind_rows(trials)
```

## Adding the log probabilities to the EEG data

We start from the mean amplitudes that we saved above:

``` r

data_n400 <- read_csv("data/eeg/all_n400data.csv")
```

In `data_n400`, the epochs of each subject are in the order of
presentation, and every trial starts with the word in position 0. We can
therefore number the trials by counting the words in position 0. We then
add the item of each trial from the logs, and the log probability of
each word.

We also join by `condition` in the first join, and `unmatched = "error"`
stops with an error if any epoch has no matching trial. This verifies
that the trials of the logs and of the EEG recording are in the same
order.

``` r

data_lp <- data_n400 |>
  mutate(position = as.numeric(substr(i.description, 3, 3))) |>
  group_by(.recording) |>
  mutate(trial = cumsum(position == 0)) |>
  ungroup() |>
  left_join(trials,
            by = c(".recording", "trial", "condition"),
            unmatched = "error") |>
  left_join(lp_critical, by = c("item", "condition", "position"))

data_lp
```

## Model

We replace `condition` with `lp`, and we fit the model to the five words
of the critical region. Because we now know the item of each epoch, we
can include by-item adjustments. As before, the by-subject adjustments
need more than the two subjects of our example, and `lmer()` warns that
the fit is singular.

``` r

m2 <- lmer(mean_amplitude ~ lp +
             (lp | .recording) +
             (lp | item),
           data = data_lp)

summary(m2)
```

The N400 is a negative deflection that is larger for less predictable
words. Less predictable words have a more negative `lp`, so we expect a
positive coefficient for `lp`.
