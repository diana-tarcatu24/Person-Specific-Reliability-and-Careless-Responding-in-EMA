# Thesis
This repository contains the R scripts and LatentGOLD syntax used for the analyses in the manuscript “Unraveling the Link Between Person-Level Careless Responding and Reliability in Ecological Momentary Assessment: Weak Associations in the WARN-D Data”.

The analyses consist of:
-Estimation of careless responding (CR) single indices and their aggregation to the person level;
-Estimation of person-specific reliability using dynamic factor analysis (DFA);
-Multilevel latent profile analysis (ML-LPA) to identify careless responses and responders;
-Sensitivity analysis;
-Descriptive statistics, figures, and basic sample descriptives.

The analyses used the WARN-D stage two (EMA stage) dataset with 1184 participants. Input data files are placed in the /data folder, separately for stage 1 and stage 2. Necessary packages are loaded in each script. 

Data availability and reproducibility
The data used in this study cannot be shared publicly due to data protection and confidentiality restrictions. Therefore, the original input data files are hidden from this repository. 
However, several scripts can be executed using the provided RDS files containing analysis results, such as CR indices, reliability estimates, and latent profile and class membership information. These files do not contain original item-level responses or personal identifiers. 
Scripts that require the original input data cannot be run independently without authorized access to the data. Note that the version of the WARN-D data obtained at a different date may slightly differ from the version used in the present study, which may affect the reproducibility of the exact results.

Script and syntax order:

1. [*01_estimate_indices_and_dfa.R*](01_estimate_indices_and_dfa.R): Computes all occasion-level CR single indices; performs DFA to derive person-specific reliability; and derives descriptives and constructs plots for reliability estimates.
2. [*02_cr_indices_associations.R*](02_cr_indices_associations.R): Derives descriptives for the occasion-level CR single indices; aggregates the CR indices to the person level using means; derives descriptives and constructs a plot of the aggregated CR indices;	performs correlational analyses (with plots) between the aggregated CR indices and person-specific reliability estimates; and prepares the CR indices for input into LatentGOLD.
3. [*03_ML_LPA_syntax.lgs*](03_ML_LPA_syntax.lgs): Contains the syntax that can be directly put in LatentGOLD to perform the ML-LPA analysis. Output has to be saved manually in LatentGOLD.
4. [*04_lpa_associations.R*](04_lpa_associations.R): Constructs a plot of the distribution of CR indices across the ML-LPA Level-1 profiles; extracts Level-2 class membership per participant from LatentGOLD output; and performs correlational analyses (with plots) between the ML-LPA Level-2 class membership and person-specific reliability.
5. [*05_sensitivity_analysis.R*](05_sensitivity_analysis.R): Prepares the data for analysis: Creates Level-1 profile-filtered datasets; performs DFA to derive person-specific reliability estimates for each profile-filtered dataset one by one; visualizes and describes each profile-filtered dataset and their reliability estimates;	performs correlational analyses (with plots) between the initial and profile-filtered reliability estimates; and visualizes changes in reliability after removal of certain profiles.
6. [*06_demographics_compliance.R*](06_demographics_compliance.R): Describes the sample in terms of basic demographics using stage 1 data file; and derives compliance numbers for the participants.

Functions:

1. [*00_functions.R*](00_functions.R): Contains all custom functions necessary for computing the CR indices and estimating person-specific reliability.

Output files:

1. [*df_indices_counts.RDS*](df_indices_counts.RDS): Contains the computed occasion-level CR indices.
2. [*cr_rel.RDS*](cr_rel.RDS): Contains the initial reliability estimates and aggregated CR indices per person.
3. [*complete.RDS*](complete.RDS): Contains the cr_rel.RDS data as well as the ML-LPA Level-2 class membership per person.
4. [*complete_all.RDS*](complete_all.RDS): Contains the complete.RDS data as well as the reliability estimates for each Level-1 profile-filtered dataset.

Other folders:

1. [**lpa/**](lpa/):
    1. [*fits_LPA.xlsx*](lpa/fits_LPA.xlsx): More organized and illustrated relevant LatentGOLD output of the ML-LPA.
    2. [*indices_unstandardized.dat*](lpa/indices_unstandardized.dat): Contains the data used for the ML-LPA analysis. It is loaded using the syntax (`03_ML_LPA_syntax.lgs`), so it does not need to be loaded manually.
    3. [*ML-LPA_syntax_withparameters.lgs*](lpa/ML-LPA_syntax_withparameters.lgs): Contains the same LatentGOLD syntax, but with estimated parameters. This can be loaded directly into LatentGOLD to obtain the complete output much more quickly.
    4. [*Model4.txt*](lpa/Model4.txt): Contains the LatentGOLD output of the selected model (Model 4). Necessary for some scripts.
2. [**rel_coef/**](rel_coef/): Contains all RDS output files from the initial reliability estimates for each participant, including prepared and raw output with all parameters. It also contains the corresponding output files for the profile-filtered datasets.
3. [**figures/**](figures/): Contains all the figures included in the manuscript and supplementary materials in PDF format.
