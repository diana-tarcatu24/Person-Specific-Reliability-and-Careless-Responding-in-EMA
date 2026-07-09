# Thesis
This repository contains the R scripts and LatentGOLD syntax used for the analyses in the manuscript “Person-Specific Reliability and Careless Responding in Ecological Momentary Assessment (EMA): A Person-Centered Perspective”.

The analyses consist of:
-Estimation of careless responding (CR) single indices and their aggregation to the person level;
-Estimation of person-specific reliability using dynamic factor analysis (DFA);
-Multilevel latent profile analysis (ML-LPA)  to identify careless responses and responders;
-Sensitivity analysis;
-Descriptive statistics, figures, and basic sample descriptives.

The analyses used the WARN-D stage two (EMA stage) dataset with 1184 participants. Input data files are placed in the /data folder, separately for stage 1 and stage 2. Necessary packages are loaded in each script. 

Script and syntax order:
1. 01_estimate_indices_and_dfa.R
	Computes all occasion-level CR single indices;
	Perform DFA to derive person-specific reliability;
	Derives descriptives and constructs plots for reliability estimates.
2. 02_cr_indices_associations.R
	Derives descriptives for the occasion-level CR single indices;
	Aggregates the CR indices to the person level using means;
	Derives descriptives and constructs a plot of the aggregated CR indices;
	Performs correlational analyses (with plots) between the aggregated CR indices and person-specific reliability estimates;
	Prepares the CR indices for input into LatentGOLD.
3. 03_ML_LPA_syntax.lgs
	Contains the syntax that can be directly put in LatentGOLD to perform the ML-LPA analysis. Output has to be saved manually in LatentGOLD.
4. 04_lpa_associations.R
	Constructs a plot of the distribution of CR indices across the ML-LPA Level-1 profiles;
	Extracts Level-2 class membership per participant from LatentGOLD output;
	Performs correlational analyses (with plots) between the ML-LPA Level-2 class membership and person-specific reliability.
5. 05_sensitivity_analysis.R
	Prepares the data for analysis: creates Level-1 profile-filtered datasets;
	Performs DFA to derive person-specific reliability estimates for each profile-filtered dataset one by one;
	Visualizes and describes each profile-filtered dataset and their reliability estimates;
	Performs correlational analyses (with plots) between the initial and profile-filtered reliability estimates;
	Visualizes changes in reliability after removal of certain profiles.
6. 06_demographics_compliance.R
	Describes the sample in terms of basic demographics using stage 1 data file;
	Derives compliance numbers for the participants.

Functions:
1. 00_functions.R
	Contains all functions necessary for computing the CR indices and estimating person-specific reliability

Output files:
1. df_indices_counts.RDS
	Contains the computed occasion-level CR indices;
2. cr_rel.RDS
	Contains the initial reliability estimates and aggregated CR indices per person;
3. complete.RDS
	Contains the cr_rel.RDS data as well as the ML-LPA Level-2 class membership per person;
4. complete_all.RDS
	Contains the complete.RDS data as well as the reliability estimates for each Level-1 profile-filtered dataset.

Other folders:
1. lpa
	a. fits_lpa.xlsx
		More organized and illustrated relevant LatentGOLD output of the ML-LPA;
	b. indices_unstandardized.dat
		Contains the data that is used for the ML-LPA analysis. Is loaded using the syntax (03_ML_LPA_syntax.lgs) so it does not need to be loaded manually.
	c. ML_LPA_syntax_withparameters
		Contains the same LatentGOLD syntax, but with estimated parameters. This can be loaded into LatentGOLD directly to get the whole output much more quickly.
	d. Model4
		Contains the LatentGOLD output of the chosen model (model 4)
		Necessary for some scripts.
2. rel_coef
	Contains all RDS output files from the initial reliability estimates for each participant, prepared or raw output with all parameters;
	Also contains these same output files for the profile-filtered datasets.

