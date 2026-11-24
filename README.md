# Tidy EEG analysis in R with eeguana
Kate Stone & Bruno Nicenboim

<!-- README.md is rendered from README.qmd. Edit README.qmd and render to update README.md -->

# Getting started

You need to have `eeguana`, `dplyr` and `ggplot2` installed. Information
for installing `eeguana` can be found on the package website:
<https://bruno.nicenboim.me/eeguana/>

The `job` package is also handy as it allows you to run long code chunks
in the background while you continue working in the console. `job` is on
CRAN so can be installed with `install.packages()`. `lme4` is also on
CRAN and is used in the final stages of this script for plotting and
analysis.

``` r
# devtools::install_github("bnicenboim/eeguana")
# devtools::install_github("bnicenboim/eeguana@experimental-fast")

library(dplyr)
library(ggplot2)
library(readr)
library(eeguana)
library(job)
library(lme4)
# library(kableExtra)
library(knitr)
library(stringr)
```

## Loading the data

The data come from an experiment manipulating predictability (high/low
cloze) and constraint (strong/weak constraint, as measured with entropy
at the target word) (Stone et al. 2023). (**table1?**) gives an example
stimulus quartet.

<div id="tbl-table1">

Table 1

<div class="cell-output-display">

| condition | constraint | cloze | context                             | critical |
|:---------:|:----------:|:-----:|:------------------------------------|:---------|
|     a     |   strong   | high  | On Annett’s terrace shone in summer |          |

too much sun in order to sit outside. Therefore she bought herself
\|a.<sub>MASC</sub> large.<sub>MASC</sub> umbrella.<sub>MASC</sub> and …
\| \| b \| strong \| low \|On Annett’s terrace shone in summer too much
sun in order to sit outside. Therefore she bought herself
\|a.<sub>MASC</sub> large.<sub>MASC</sub> hat.<sub>MASC</sub> and … \|
\| c \| weak \| low \|Annett likes it really cozy when she finds some
time for herself. Therefore she bought herself \|a.<sub>MASC</sub>
large.<sub>MASC</sub> umbrella.<sub>MASC</sub> and … \| \| d \| weak \|
low \|Annett likes it really cozy when she finds some time for herself.
Therefore she bought herself \|a.<sub>MASC</sub> large.<sub>MASC</sub>
hat.<sub>MASC</sub> and … \|

Example stimulus from Stone, Nicenboim et al. (2023)

</div>

</div>

Download the folder `data` from the repository. This contains the raw
EEG recordings in [BIDS](https://bids.neuroimaging.io/index.html)
format, with each subject’s data in their own folder. Edit the paths
below to match the directory you saved the data folder in.

`eeguana` can read file type from most EEG recording software. Today’s
data was recorded in BrainVision, so has three files per participant:
`1.vhdr`,`1.vmrk`, and `1.eeg`. The header file (`1.vhdr`) contains the
metadata and links to the other two files, the marker file (`.vmrk`)
contains the triggers and other events in the samples, and the EEG file
(`.eeg`) contains the signals at every sample for every channel
recorded. Loading the header file (`.vhdr`) will therefore automatically
load all files.

For now we will load one subject, but later you can build this into a
loop to load and preprocess all subjects:

``` r

subjects <- 33

filename <- paste0("./data/eeg/sub-", subjects[1], "/", subjects[1], ".vhdr")

dat <- read_vhdr(filename, .recording = subjects[1])
```

An `eeguana` data object, called an `eeg_lst`, has three tables; the
`.signal` table, where the EEG amplitudes for each electrodes are
stored:

``` r

dat$.signal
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
##                    FC5           FC1           FC2           FC6            M1
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -11688.26     -9357.071     -6353.451     -2131.254             0
##       2:     -11679.03     -9350.653     -6347.566     -2126.215             0
##       3:     -11684.05     -9358.781     -6355.878     -2130.684             0
##       4:     -11700.75     -9375.131     -6373.533     -2146.242             0
##       5:     -11707.85     -9385.632     -6383.445     -2154.812             0
##      ---                                                                      
## 2836926:     -20527.93    -20396.146    -12552.426     -3182.077             0
## 2836927:     -20535.03    -20407.732    -12565.428     -3191.897             0
## 2836928:     -20538.67    -20412.789    -12572.195     -3198.996             0
## 2836929:     -20540.51    -20416.340    -12576.333     -3201.570             0
## 2836930:     -20539.26    -20412.479    -12573.316     -3200.007             0
##                     T7            C3            Cz            C4            T8
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -4853.176     -7186.132     -6705.398     -5291.337     -372.9860
##       2:     -4852.128     -7178.739     -6699.698     -5284.551     -365.6300
##       3:     -4854.684     -7184.643     -6704.829     -5288.449     -366.4759
##       4:     -4865.461     -7197.368     -6719.504     -5304.449     -382.2362
##       5:     -4866.527     -7202.444     -6725.425     -5312.081     -396.4700
##      ---                                                                      
## 2836926:     -7284.702    -21227.100    -16523.820    -15570.722     -735.8759
## 2836927:     -7290.127    -21235.355    -16532.445    -15579.218     -744.2249
## 2836928:     -7291.948    -21237.895    -16537.611    -15584.496     -748.0684
## 2836929:     -7294.504    -21238.262    -16538.789    -15587.953     -752.6292
## 2836930:     -7293.603    -21234.088    -16536.105    -15586.353     -753.2544
##                     M2           CP5           CP1           CP2           CP6
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -554.8447     -9831.294     -5062.804     -6033.428     -10708.18
##       2:     -548.4266     -9825.152     -5057.839     -6028.500     -10705.09
##       3:     -547.8013     -9826.642     -5059.972     -6031.000     -10705.94
##       4:     -552.4540     -9841.703     -5074.003     -6043.837     -10716.87
##       5:     -555.0286     -9843.523     -5079.152     -6048.379     -10726.32
##      ---                                                                      
## 2836926:      447.8517    -16431.961     -9595.112     -8707.794     -19321.79
## 2836927:      443.1439    -16437.811     -9604.913     -8715.021     -19326.97
## 2836928:      442.7025    -16438.986     -9607.028     -8718.203     -19330.67
## 2836929:      439.8152    -16440.127     -9608.003     -8721.017     -19334.00
## 2836930:      436.1005    -16435.787     -9605.115     -8718.442     -19331.26
##                     P7            P3            Pz            P4            P8
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -29323.39     -13167.88     -13464.31     -7784.910     -9207.983
##       2:     -29319.10     -13162.68     -13459.90     -7780.864     -9203.312
##       3:     -29319.01     -13164.43     -13461.88     -7783.844     -9203.147
##       4:     -29332.80     -13179.25     -13474.19     -7794.877     -9208.738
##       5:     -29332.25     -13181.97     -13477.48     -7800.174     -9213.795
##      ---                                                                      
## 2836926:     -26248.03     -19221.52     -20573.78    -12731.600    -16714.947
## 2836927:     -26257.04     -19228.33     -20581.26    -12738.367    -16720.684
## 2836928:     -26253.12     -19229.14     -20584.11    -12741.861    -16724.473
## 2836929:     -26254.80     -19229.95     -20586.01    -12744.619    -16726.643
## 2836930:     -26253.53     -19224.94     -20582.47    -12740.611    -16724.088
##                    POz            O1            Oz            O2          EOGH
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -3606.666     -13423.87     -15097.18     -13907.35    -16256.761
##       2:     -3603.024     -13421.26     -15093.15     -13905.78    -16242.232
##       3:     -3605.838     -13419.04     -15091.61     -13903.01    -16244.530
##       4:     -3619.869     -13433.75     -15107.05     -13919.08    -16236.752
##       5:     -3623.363     -13435.53     -15108.93     -13921.97    -16221.525
##      ---                                                                      
## 2836926:     -5548.208     -19422.62     -19763.70     -19685.87     -9203.129
## 2836927:     -5555.987     -19427.88     -19770.96     -19691.90     -9216.131
## 2836928:     -5558.396     -19427.73     -19770.98     -19691.85     -9218.245
## 2836929:     -5559.315     -19429.66     -19773.28     -19694.48     -9220.011
## 2836930:     -5557.017     -19428.36     -19772.36     -19692.90     -9210.963
##                   EOGV
##          <channel_dbl>
##       1:     -3353.674
##       2:     -3338.392
##       3:     -3360.589
##       4:     -3447.426
##       5:     -3486.064
##      ---              
## 2836926:    -12014.316
## 2836927:    -12032.265
## 2836928:    -12043.630
## 2836929:    -12045.396
## 2836930:    -12042.986

# or 

signal_tbl(dat)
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
##                    FC5           FC1           FC2           FC6            M1
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -11688.26     -9357.071     -6353.451     -2131.254             0
##       2:     -11679.03     -9350.653     -6347.566     -2126.215             0
##       3:     -11684.05     -9358.781     -6355.878     -2130.684             0
##       4:     -11700.75     -9375.131     -6373.533     -2146.242             0
##       5:     -11707.85     -9385.632     -6383.445     -2154.812             0
##      ---                                                                      
## 2836926:     -20527.93    -20396.146    -12552.426     -3182.077             0
## 2836927:     -20535.03    -20407.732    -12565.428     -3191.897             0
## 2836928:     -20538.67    -20412.789    -12572.195     -3198.996             0
## 2836929:     -20540.51    -20416.340    -12576.333     -3201.570             0
## 2836930:     -20539.26    -20412.479    -12573.316     -3200.007             0
##                     T7            C3            Cz            C4            T8
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -4853.176     -7186.132     -6705.398     -5291.337     -372.9860
##       2:     -4852.128     -7178.739     -6699.698     -5284.551     -365.6300
##       3:     -4854.684     -7184.643     -6704.829     -5288.449     -366.4759
##       4:     -4865.461     -7197.368     -6719.504     -5304.449     -382.2362
##       5:     -4866.527     -7202.444     -6725.425     -5312.081     -396.4700
##      ---                                                                      
## 2836926:     -7284.702    -21227.100    -16523.820    -15570.722     -735.8759
## 2836927:     -7290.127    -21235.355    -16532.445    -15579.218     -744.2249
## 2836928:     -7291.948    -21237.895    -16537.611    -15584.496     -748.0684
## 2836929:     -7294.504    -21238.262    -16538.789    -15587.953     -752.6292
## 2836930:     -7293.603    -21234.088    -16536.105    -15586.353     -753.2544
##                     M2           CP5           CP1           CP2           CP6
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -554.8447     -9831.294     -5062.804     -6033.428     -10708.18
##       2:     -548.4266     -9825.152     -5057.839     -6028.500     -10705.09
##       3:     -547.8013     -9826.642     -5059.972     -6031.000     -10705.94
##       4:     -552.4540     -9841.703     -5074.003     -6043.837     -10716.87
##       5:     -555.0286     -9843.523     -5079.152     -6048.379     -10726.32
##      ---                                                                      
## 2836926:      447.8517    -16431.961     -9595.112     -8707.794     -19321.79
## 2836927:      443.1439    -16437.811     -9604.913     -8715.021     -19326.97
## 2836928:      442.7025    -16438.986     -9607.028     -8718.203     -19330.67
## 2836929:      439.8152    -16440.127     -9608.003     -8721.017     -19334.00
## 2836930:      436.1005    -16435.787     -9605.115     -8718.442     -19331.26
##                     P7            P3            Pz            P4            P8
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -29323.39     -13167.88     -13464.31     -7784.910     -9207.983
##       2:     -29319.10     -13162.68     -13459.90     -7780.864     -9203.312
##       3:     -29319.01     -13164.43     -13461.88     -7783.844     -9203.147
##       4:     -29332.80     -13179.25     -13474.19     -7794.877     -9208.738
##       5:     -29332.25     -13181.97     -13477.48     -7800.174     -9213.795
##      ---                                                                      
## 2836926:     -26248.03     -19221.52     -20573.78    -12731.600    -16714.947
## 2836927:     -26257.04     -19228.33     -20581.26    -12738.367    -16720.684
## 2836928:     -26253.12     -19229.14     -20584.11    -12741.861    -16724.473
## 2836929:     -26254.80     -19229.95     -20586.01    -12744.619    -16726.643
## 2836930:     -26253.53     -19224.94     -20582.47    -12740.611    -16724.088
##                    POz            O1            Oz            O2          EOGH
##          <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl> <channel_dbl>
##       1:     -3606.666     -13423.87     -15097.18     -13907.35    -16256.761
##       2:     -3603.024     -13421.26     -15093.15     -13905.78    -16242.232
##       3:     -3605.838     -13419.04     -15091.61     -13903.01    -16244.530
##       4:     -3619.869     -13433.75     -15107.05     -13919.08    -16236.752
##       5:     -3623.363     -13435.53     -15108.93     -13921.97    -16221.525
##      ---                                                                      
## 2836926:     -5548.208     -19422.62     -19763.70     -19685.87     -9203.129
## 2836927:     -5555.987     -19427.88     -19770.96     -19691.90     -9216.131
## 2836928:     -5558.396     -19427.73     -19770.98     -19691.85     -9218.245
## 2836929:     -5559.315     -19429.66     -19773.28     -19694.48     -9220.011
## 2836930:     -5557.017     -19428.36     -19772.36     -19692.90     -9210.963
##                   EOGV
##          <channel_dbl>
##       1:     -3353.674
##       2:     -3338.392
##       3:     -3360.589
##       4:     -3447.426
##       5:     -3486.064
##      ---              
## 2836926:    -12014.316
## 2836927:    -12032.265
## 2836928:    -12043.630
## 2836929:    -12045.396
## 2836930:    -12042.986
```

the `.events` table, where triggers and markers from the recording
software are stored:

``` r

dat$.events 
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

# or 

events_tbl(dat)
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
```

and the `.segments` table, where epoched segments are stored. Segments
will start/end anywhere a boundary is marked in the data, either during
the recording process (e.g., the recording was paused to check some
electrodes), or during preprocessing (e.g., you might be working with a
dataset that has already had breaks or non-relevant conditions/blocks
removed). Any epoching you do during processing will also be reflected
in the `.segments` table:

``` r

dat$.segments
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

# or

segments_tbl(dat)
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

Always a good idea to look at the data:

``` r
eeg_browse(dat)
```

# Pre-processing

## Using any existing pre-processing

Some intervals may be marked as “bad” by BrainVision because someone did
some pre-processing before you, so you can remove them from the data.

Note that `eeguana` has wrappers for many dplyr commands for the EEG
data. These commands always return an entire `eeg_lst` object so that
they can be piped using `magrittr`’s pipe, `|>`.

``` r

dat <- dat |> eeg_events_to_NA(.type == "Bad Interval") # or whatever the intervals are marked as
```

## Downsampling

To increase computational speed, EEG data is commonly downsampled from
its original recording rate. Or there may be discrepancies in the
original recording rate that need to be fixed (e.g., the EEG was
accidentally recorded using a different experiment’s parameters). This
step could be skipped, however, if compute is not an issue.

``` r

if(summary(dat)$sampling_rate == 1000){
  
  dat <- eeg_downsample(dat, q = 2)
  
  message("Downsampling to ", summary(dat)$sampling_rate, " Hz")
  
}
```

## Relabel channels

You might want to edit channel (electrode) labels, either due to a
mistake, or preference, or differences between labs if conducting
multi-centre studies. You can do this via the `channels_tbl`, which is a
component of the `.signal` table:

``` r

# there are no actual channels LO2 and IO2, this is just an example:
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
during recording. But you might need it - for example, in our data, the
right mastoid was used as the online reference, but later we want to
compute a new, offline reference which is the average of the right and
left mastoids. So we can add a channel of zeros for the online reference
here:

``` r

dat <- dat %>% eeg_mutate(M2 = channel_dbl(0))
```

## Add channel positions

If channel spatial positions are not contained in the raw data, you can
add them manually. `layout_32_1020` is already an object in `eeguana`,
but you could add your own.

Fieldtrip has a [range of standard
layouts](https://www.fieldtriptoolbox.org/template/layout/) which can be
exported as a text file and imported into R as a data frame or tibble.
The data frame can then be added to the channel table as below.

``` r

channels_tbl(dat) <- select(channels_tbl(dat), .channel) %>%
  left_join(layout_32_1020)
```

## Filtering

For word or sentence processing experiments, a common band pass filter
is 0.1 to 30 Hz. We apply it here to all channels except the eye
channels. We don’t segment yet, because discontinuities in the signal
create artifacts at the edges of a segment. The default is a finite
impulse response (FIR) filter, but you can change it to various methods
of infinite impulse response (IIR) filtering, including the Butterworth
filter. `eeguana` also has options for high or low pass-only filters
(`eeg_filt_low_pass`, `eeg_filt_high_pass`). Luck (2005) has a thorough
chapter on filtering.

``` r
dat_filt <- eeg_filt_band_pass(dat, -EOGH, -EOGV, .freq = c(.01, 30))
```

Inspect the data after filtering:

``` r
eeg_browse(dat_filt)
```

## Re-referencing

It is typical to compute a new, average reference for the offline data,
because the online reference is often only a single electrode, which can
bias the data depending on its location. Here we reference to the
average of the left and right mastoid electrodes:

``` r

dat_filt <- dat_filt %>%
  eeg_rereference(-EOGH, -EOGV, .ref = c("M1", "M2"))
```

## Removing eye artifacts with independent component analysis (ICA)

We want to apply ICA to as much data as possible, but to
“representative” data, i.e., to reading during the experiment rather
than reading the instructions or taking a break. For the same reason, we
want to the ignore artifacts that we are sure do not represent brain
activity due to extreme amplitudes.

First we cut the data into segments that reflect whole sentences using
`eeg_segment()`. We use the sentence beginning `s131` and end `s132`
triggers, meaning that every else is excluded.

Optional: Mark large artifacts with `eeg_artif_minmax()`: the definition
of a large artifact here is a differences of 200 microvolts between
peaks in a 200 ms time window. Optional because some people have very
large amplitude blinks and marking these as artifacts may actually
impede ICA.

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

Now we can run ICA, removing the eye and reference electrodes, and
ignoring the artifacts (artifacts are ignored by default). Setting a
seed means you’ll get the same component IDs each time you run it. If
the ICA fails, try a different seed.

``` r
set.seed(123)

dat_ica <- dat_s |>
  eeg_ica(-EOGH, -EOGV, -M1, -M2, .method = adapt_fast_ICA, 
          .ignore = .type == "artifact")
```

We can manually inspect the ICA components:

``` r

dat_ica |> plot_components()
```

![](README_files/figure-commonmark/plot_ica-1.png)

and look at the correlation with the eye channels:

``` r

eeg_ica_summary_tbl(dat_ica)
##     .recording    EOG   .ICA           cor          var
##          <num> <char> <char>         <num>        <num>
##  1:         33   EOGH   ICA3 -0.0305647831  0.413386526
##  2:         33   EOGV   ICA3  0.0009800926  0.413386526
##  3:         33   EOGV   ICA4 -0.0107957553  0.052645053
##  4:         33   EOGH   ICA4  0.0016088465  0.052645053
##  5:         33   EOGH  ICA13  0.0463245646  0.039580368
##  6:         33   EOGV  ICA13 -0.0199493848  0.039580368
##  7:         33   EOGV  ICA20  0.0565270376  0.031585044
##  8:         33   EOGH  ICA20 -0.0068990262  0.031585044
##  9:         33   EOGH  ICA24  0.0337267277  0.022074582
## 10:         33   EOGV  ICA24 -0.0191450629  0.022074582
## 11:         33   EOGH  ICA25 -0.0664990314  0.020688529
## 12:         33   EOGV  ICA25  0.0250307476  0.020688529
## 13:         33   EOGV   ICA8  0.2166393012  0.019160881
## 14:         33   EOGH   ICA8 -0.1199707558  0.019160881
## 15:         33   EOGV   ICA1 -0.0544337802  0.015762224
## 16:         33   EOGH   ICA1 -0.0299427306  0.015762224
## 17:         33   EOGV   ICA9  0.0697458526  0.015745118
## 18:         33   EOGH   ICA9 -0.0417204485  0.015745118
## 19:         33   EOGH   ICA2  0.0702979178  0.014940169
## 20:         33   EOGV   ICA2 -0.0609261927  0.014940169
## 21:         33   EOGH   ICA5  0.0712047860  0.013858857
## 22:         33   EOGV   ICA5 -0.0071345754  0.013858857
## 23:         33   EOGV  ICA21  0.0251040888  0.012988613
## 24:         33   EOGH  ICA21 -0.0188249285  0.012988613
## 25:         33   EOGV  ICA16 -0.0605012126  0.011917511
## 26:         33   EOGH  ICA16  0.0489117158  0.011917511
## 27:         33   EOGV  ICA30  0.0315614364  0.011146401
## 28:         33   EOGH  ICA30 -0.0238600102  0.011146401
## 29:         33   EOGV   ICA6 -0.0969547111  0.010148792
## 30:         33   EOGH   ICA6  0.0446186164  0.010148792
## 31:         33   EOGV  ICA15 -0.0254164480  0.009769114
## 32:         33   EOGH  ICA15  0.0125893840  0.009769114
## 33:         33   EOGV  ICA26 -0.0591365866  0.009707792
## 34:         33   EOGH  ICA26  0.0165128566  0.009707792
## 35:         33   EOGV  ICA10  0.0696358229  0.008069138
## 36:         33   EOGH  ICA10 -0.0440571763  0.008069138
## 37:         33   EOGV  ICA11  0.0446984493  0.006119974
## 38:         33   EOGH  ICA11 -0.0441925761  0.006119974
## 39:         33   EOGH  ICA22 -0.0195052283  0.005985769
## 40:         33   EOGV  ICA22  0.0088688370  0.005985769
## 41:         33   EOGV  ICA12 -0.1559277111  0.005969467
## 42:         33   EOGH  ICA12  0.0782280438  0.005969467
## 43:         33   EOGH  ICA28 -0.0374869140  0.005427296
## 44:         33   EOGV  ICA28  0.0330403350  0.005427296
## 45:         33   EOGH   ICA7 -0.0294741615  0.004540291
## 46:         33   EOGV   ICA7  0.0291455740  0.004540291
## 47:         33   EOGH  ICA27 -0.0090410249  0.001967638
## 48:         33   EOGV  ICA27 -0.0013004436  0.001967638
## 49:         33   EOGV  ICA23 -0.0513366906 -0.001540050
## 50:         33   EOGH  ICA23  0.0093675853 -0.001540050
## 51:         33   EOGV  ICA19 -0.0553981569 -0.001704106
## 52:         33   EOGH  ICA19  0.0129446777 -0.001704106
## 53:         33   EOGV  ICA14  0.0563741446 -0.002818211
## 54:         33   EOGH  ICA14 -0.0551060905 -0.002818211
## 55:         33   EOGV  ICA18 -0.0489633472 -0.006357407
## 56:         33   EOGH  ICA18  0.0127808550 -0.006357407
## 57:         33   EOGH  ICA29 -0.0251119549 -0.012304414
## 58:         33   EOGV  ICA29  0.0250200992 -0.012304414
## 59:         33   EOGH  ICA17  0.0328680955 -0.066059597
## 60:         33   EOGV  ICA17 -0.0046705635 -0.066059597
##     .recording    EOG   .ICA           cor          var
##          <num> <char> <char>         <num>        <num>
```

It might be unclear from the above which component, if any, reflects eye
artifact. So we can look more closely at the components that are likely
to be related to eye movements:

``` r
to_remove <- eeg_browse(dat_ica)
```

The clearest eye component is ICA3, so remove just that one. You might
consider saving an intermediate file at this point, especially if the
datasets are large and ICA takes a long time.

``` r

dat_icaed <- dat_ica |>
  # eeg_ica_keep(-to_remove$`1`[1]) |>
  eeg_ica_keep(-ICA3) |>
  as_eeg_lst()

# save the corrected file
saveRDS(dat_icaed, paste0("./data/eeg/sub-", subjects[1], "/", subjects[1], "_ica.rds"))

# log the component(s) removed
write_csv(
  data.frame(
    removed_components = "ICA3"
  ), 
  paste0("./data/eeg/sub-", subjects[1], "/", subjects[1], "_ica_removed.csv"))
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
to just the target stimulus; in our case, the target word. Target words
are indicated by the triggers `sx1-sx4`, each `x` corresponding to a
number for one of the four conditions. the `.lim` argument defines the
size of the epoch; in our case, 200 ms before stimulus onset to 1000 ms
after onset. We keep a pre-stimulus period because this is later used as
a baseline.

We can also use `dplyr`-like verbs to give the epochs more meaningful
labels.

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
the `eeg_artif_minmax` and `eeg_artif_step` functions.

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

# make artifacts NA
dat_clean <- dat_art |>
  eeg_events_to_NA(.type == "artifact", .entire_seg = TRUE, .all_chs = FALSE, .drop_events = TRUE)

# save the rejected segment IDs (good for reproducibility and reporting proportion of data excluded)
write_csv(data.frame(rejected_segs = bad,
                     cond = affected_conds), 
          paste0("./data/eeg/sub-", 
                 subjects[1], "/", subjects[1], "_rejected_segs.csv"))
```

One last check to make sure the file is nice and clean:

``` r
eeg_browse(dat_clean)
```

## Baseline correction

Finally, we correct the post-stimulus signal using the average of the
pre-stimulus baseline:

``` r

dat_clean <- eeg_baseline(dat_clean, .lim = -199, .unit = "milliseconds")
```

## Save the file

The fully pre-processed file can now be saved:

``` r

saveRDS(dat_clean, paste0("./data/eeg/sub-", subjects[1], "/", subjects[1], "_clean.rds"))
```

# Visualisation

With some `ggplot` skills, we can create customised plots. `ggplot` is
overloaded to work on an `eeg_lst` by first downsampling the signal when
necessary, and converting it to a long-format data frame that is feed
into `ggplot`. This object can then be customised. Notice that the
channels, or component names are in a `.key` column and their amplitude
in `.value` column, and instead of samples there are now `.time` in
seconds.

``` r

# ggplot uses a table that looks like this:
dat_clean |> 
  eeg_filter(.id %in% 1:3) |>
  as.data.frame() |> 
  head()
##        .time .id .key    .value .recording segment     type description
## 1 -0.1992188   1  Fp1 0.5928886         33       1 Stimulus        s131
## 2 -0.1972656   1  Fp1 2.5120526         33       1 Stimulus        s131
## 3 -0.1953125   1  Fp1 4.0986944         33       1 Stimulus        s131
## 4 -0.1933594   1  Fp1 5.2512439         33       1 Stimulus        s131
## 5 -0.1914062   1  Fp1 5.9203137         33       1 Stimulus        s131
## 6 -0.1894531   1  Fp1 6.1084475         33       1 Stimulus        s131
##     i.type i.description condition
## 1 Stimulus           s20         b
## 2 Stimulus           s20         b
## 3 Stimulus           s20         b
## 4 Stimulus           s20         b
## 5 Stimulus           s20         b
## 6 Stimulus           s20         b

# plot our file:
dat_clean |>
  eeg_select(Cz, CP1, CP2, P3, Pz, P4) |>
  ggplot(aes(x = .time, y = .value)) +
  geom_line(alpha = .1, aes(group = .id, color = condition)) +
  stat_summary(
    fun = "mean", geom = "line", alpha = 1, size = 1.5,
    aes(color = condition)
  ) +
  facet_wrap(~.key) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = .17, linetype = "dotted") +
  theme(legend.position = "bottom")
```

![](README_files/figure-commonmark/plot_raw-1.png)

We can investigate the signal by averaging the channels of the occipital
and parietal lobes using `transmute()`, and the special function,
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
    fun = "mean", geom = "line", alpha = 1, size = 1,
    aes(color = condition)
  ) +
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
  theme_eeguana()

erps_plot |> plot_in_layout()
```

![](README_files/figure-commonmark/plot_inlayout-1.png)

Another possibility is to create a topographic plot, by first extracting
segments that include only the N400 window, creating a table with
interpolated amplitudes and using the ggplot wrapper `plot_topo()`.

``` r

dat_clean |>
  filter(condition %in% c("a","b","c","d")) |>
  eeg_filter(between(as_time(.sample, .unit = "s"), .3, .5)) |>
  eeg_group_by(condition) |>
  eeg_summarize(across_ch(mean, na.rm = TRUE)) |>
  plot_topo() +
  annotate_head() +
  geom_contour() +
  annotate_electrodes(colour = "black") +
  facet_grid(~condition)
```

![](README_files/figure-commonmark/plot_topo-1.png)

For more specialised plots or analyses, it might be necessary to extract
the data in long data frame format first.

``` r

dat_clean <- readRDS(paste0("./data/eeg/sub-", subjects[1], "/", subjects[1], "_clean.rds"))


df_avg <- dat_clean |>
  # calculate average amplitude over the N400 region
  transmute(posterior = chs_mean(Cz, CP1, CP2, P3, Pz, P4, na.rm = TRUE)) |>
  as_tibble() |>
  # average amplitude across trials
  group_by(.time, .key, i.description, condition) |>
  summarise(amplitude = mean(.value, na.rm = TRUE))

head(df_avg)
## # A tibble: 6 × 5
## # Groups:   .time, .key, i.description [6]
##    .time .key      i.description condition amplitude
##    <dbl> <chr>     <chr>         <chr>         <dbl>
## 1 -0.199 posterior s10           a            -4.32 
## 2 -0.199 posterior s11           a            -2.24 
## 3 -0.199 posterior s12           a            -3.55 
## 4 -0.199 posterior s13           a            -3.15 
## 5 -0.199 posterior s14           a             0.764
## 6 -0.199 posterior s20           b            -4.31
```

Then we can use the dataframe with `ggplot`:

``` r

df_avg |>
  filter(i.description %in% c("s13","s23","s33","s43")) |>
  ggplot(aes(.time, amplitude)) +
  geom_line(aes(colour = condition), size = 1) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  # set lower and upper y-axis limits - negative is typically plotted up:
  ylim(11, -20) +
  # add axis labels
  ylab(expression(paste("Amplitude (", mu, "V)"))) +
  xlab("Time (ms)") +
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
large `eeg_lst` object using `eeg_bind`. However, either of these
options could be computationally heavy depending on the size of your
files.

One thing to consider at this step is the level of averaging you want to
do. Below we average over the N400 scalp region of interest
(centro-posterior electrodes), but not over trials, because this allows
computation of more precise confidence intervals when computing the
grand average.

``` r

df_region_avg <- dat_clean |>
  transmute(posterior = chs_mean(Cz, CP1, CP2, P3, Pz, P4, na.rm = TRUE)) |>
  as_tibble() 

write_csv(df_region_avg, paste0("./data/eeg/sub-", subjects[1], "/", subjects[1], "_plottingdata.csv"))
```

# Analysis

As for the plotting data, to adhere to BIDS, the first step is to
compute a file of ERP data per participant. These separate files are
read in later in a loop. Contrary to the plotting data above, here we
compute one average EEG amplitude value per item for the whole N400 time
window (300-500 ms), rather than extract EEG amplitude at every time
point. This is a common way of analysing the N400, but there are other
methods.

``` r

cleanfile <- paste0("./data/eeg/sub-", subjects[1], "/", subjects[1], "_clean.rds")

dat_clean <- readRDS(cleanfile)

df_N400 <- dat_clean |>
  transmute(posterior = chs_mean(Cz, CP1, CP2, P3, Pz, P4, POz, na.rm = TRUE)) |>
  as_tibble() |>
  subset(between(.time, .3, .5)) %>%
  group_by(.recording, segment, condition, i.description) %>%
  summarise(mean_amplitude = mean(.value, na.rm = TRUE)) %>%
  arrange(.recording, segment, condition)

write_csv(df_N400, paste0("./data/eeg/sub-", subjects[1], "/", subjects[1], "_n400data.csv"))
```

These files can then be loaded iteratively to create the group analysis
dataframe:

``` r

#| eval: FALSE

# subjects <- c(33)
# 
# data_n400 <- data.frame()
# 
# for(s in subjects){
#   
#   datafile <- paste0("./data/eeg/sub-", subjects[s], 
#                      "/", subjects[s], "_data.csv")
#   
#   dat <- read_csv(datafile)
#   
#   data_n400 <- bind_rows(data_n400, dat)
#   
# }
```

An analysis can then be carried out using your preferred method. Here we
use a linear mixed effects model from `lme4`.

``` r
m1 <- lmer(.value ~ condition + 
             (condition | .recording) + 
             (condition | segment),
           data = data_n400)

summary(m1)
```

# Exercises

1.  Try the above on a dataset with less clear eye artifacts:
    subject 10. How did you decide which component, if any, to remove?
    How could you automate this?

2.  Try making the preprocessing steps into a fully automated loop.

#### References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-stoneUnderstandingEffectsConstraint2023" class="csl-entry">

Stone, Kate, Bruno Nicenboim, Shravan Vasishth, and Frank Rösler. 2023.
“Understanding the Effects of Constraint and Predictability in ERP.”
*Neurobiology of Language* 4 (2): 221–56.
<https://doi.org/10.1162/nol_a_00094>.

</div>

</div>
