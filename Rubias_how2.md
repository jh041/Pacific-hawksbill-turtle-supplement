## Starting with Rubias formatted genotypes, this document will cover genetic assignment tests for hawksbill turtles

### For this exercise you will need the R package [rubias](https://eriqande.github.io/rubias/) installed in R. Rubias is no longer supported on CRAN but archived versions are relatively easy to install without too much trouble. 

##### First, import the data files "baseline_msats_mhaps.txt", "baseline_msats_mhaps_3pop.txt", and "Mixture_mhaps_msats.txt", which can be found in the same directory as this file.

	mixture_hapSats <- read.table("Mixture_mhaps_msats.txt", header=T, stringsAsFactors=FALSE, tryLogical=FALSE)
	pop3_base <- read.table("baseline_mhaps_msats_3pop.txt", header=T, stringsAsFactors=F, tryLogical=FALSE)
	h_base <- read.table("baseline_mhaps_msats.txt", header=T, stringsAsFactors = FALSE, tryLogical = FALSE)

##### Please note that the tryLogical=FALSE option is necessary here because the microhaplotye genotypes are coded as characters, some of which represent a single nucleotide base pair as a letter, like T. But if you read a T into R this way, it interprets it as a TRUE/FALSE logical variable, not a character. This format change with throw and error when you try and run Rubias.

##### This is what the mixture data frame looks like...

	> mixture_hapSats
	   sample_type repunit collection       indiv Turtle_10023 Turtle_10023.1
	1      mixture      NA       Guam GM_c_174055       AGCAGG         AGCAGG
	2      mixture      NA       Guam GM_c_174059       AGCAGG         AGCAGG
	3      mixture      NA       Guam GM_c_174633       AGCCGG         AGCCGG
	4      mixture      NA       Guam GM_c_185364       AGCAGG         AGCAGG
	5      mixture      NA       Guam GM_c_185365       AGCAGG         AGTAGG
	6      mixture      NA       Guam GM_c_215040       AGCAGG         AGCAGG
	7      mixture      NA       Guam GM_c_215043       AGTAGG         AACAGG
	8      mixture      NA       Guam GM_c_215044         <NA>           <NA>
	9      mixture      NA       Guam GM_c_215045       AGTAGG         AACAGG
	10     mixture      NA       Guam GM_c_215046       AGCAGG         AGCAGG
	
##### The first four columns are identifiers. Data starts on the fifth column. Alleles are in separate columns. Notice there is no repunit for the individuals, because that is what we are solving for.

##### The baseline files are similar...

	   sample_type repunit collection       indiv Turtle_10023
	73   reference    WPac       WPac NT_n_214492       AGCAGG
	74   reference    WPac       WPac NT_n_214496       AGCAGG
	75   reference    WPac       WPac PG_n_214597       AGCAGG
	76   reference    WPac       WPac PG_n_214637       AGCAGG
	77   reference    WPac       WPac PG_n_214638       AGCAGG
	78   reference    WPac       WPac PG_n_214649       AGCAGG
	79   reference    WPac       WPac PG_n_214650       AGTAGG
	80   reference    WPac       WPac PG_n_214651       AGCAAG

##### I can tell the population of each individual just by looking at the sample ID's, so I don't need separate labels for the repunit and collection but for many studies that would be useful.

### Next step, power analysis

##### Before you can start assigning individuals to baseline reporting units, you need to assess the accuracey of assignments and estimate the rate of misassignment. In Rubias there are two ways to do this.

##### The first way is a self-assignment test, which does exactly what it sounds like, taking baseline individuals and testing how easily they can be assigned to their known population.

	h_self_ass <- self_assign(reference = pop3_base, gen_start_col = 5)	

##### To avoid overfitting the data, this function uses a leave-one-out approach so that the data being used to inform the analysis isn't the exact same data being analyzed.

##### The output of this test must be summarized. This is the way I do it...

	### I'm pretty sure I got this first block of code from the rubias manual
	
	sa_to_repu <- h_self_ass %>%
	group_by(indiv, collection, repunit, inferred_repunit) %>%
	summarise(repu_scaled_like = sum(scaled_likelihood), .groups = "drop_last")
	
	### But then I run a for loop to summarize the self-assignment rates for each repunit
	
	the=NULL
	
	for(i in length(levels(as.factor(sa_to_repu$indiv)))) the <- rbind.data.frame(the, sa_to_repu[which(sa_to_repu$repunit == sa_to_repu$inferred_repunit),3:5])
	hello <- the %>% group_by(repunit) %>% summarise(mean_pp = mean(repu_scaled_like))
	
	hello
	A tibble: 3 × 2
	repunit mean_pp
	<chr>     <dbl>
	EPac      1.000
	Hawaii    0.864
	WPac      1.000
	

##### These are pretty good assignment rates, and it is because the population structure between these regions is very strong, making it easy to distinguish turtles on this spatial scale.

##### The second way to test the accuracy of assignments is to simulate individuals using population allele frequencies.
##### You can simulate as many individuals as you like, but I find that 50-100 is sufficient.

	ref_3pop_sims <- assess_reference_loo(reference = complete_3pop_baseline, gen_start_col=5, reps = 9999, mixsize=50, return_indiv_posteriors = TRUE)	

##### This output also needs to be summarized 

	repu_pofzs <- ref_3pop_sims$indiv_posteriors %>%
	filter(repunit == simulated_repunit) %>%
	group_by(iter, indiv, simulated_collection, repunit) %>%
	summarise(repu_PofZ = sum(PofZ)) %>%
	ungroup() %>%
	arrange(repunit,simulated_collection) %>%
	mutate(repunit = factor(repunit, levels=unique(repunit)))

	for(i in levels(factor(repu_pofzs$repunit))){print(mean(repu_pofzs$repu_PofZ[which(repu_pofzs$repunit==i)]))}
	[1] 0.9999978
	[1] 0.8695833
	[1] 1
	

##### As you can see, the accuracy estimates of both the self-assignment and simulation tests are strong and consistent. This is one of the perks of working on sea turtles (especially hawksbills); they tend to have well-structured populations that lend them selves well to population assignment... if you have enough genetic markers.  

##### For this paper, we did a hierarchical population assignment, where each individual in the mixture collection was first assigned to a region, and then to a population within that region. These subpopulaton assignments also need to be assessed for accuracy.

##### It helps to do these regional tests individually, so first you need to break up your regional baseline data (h_base) into regional baseline sample sets.

	haw_base <- h_base[which(h_base$repunit %in% c("Maui","Molokai","Kamehame","Pohue","Apua")),]
	Epac_base <- h_base[which(h_base$repunit %in% c("Ecuador","Nicaragua")),]
	Wpac_base <- h_base[which(h_base$repunit %in% c("Vanuatu","Palau","NTerritory","WAustralia","PNG","Solomon","Fiji","ASamoa")),]
	
##### Here, I'll show you how to do this for the Hawaiian region

	haw_self_ass <- self_assign(reference = haw_base, gen_start_col = 5)
	
	sa_to_repu <- haw_self_ass %>%
	group_by(indiv, collection, repunit, inferred_repunit) %>%
	summarise(repu_scaled_like = sum(scaled_likelihood), .groups = "drop_last")
	 
	the=NULL
	for(i in length(levels(as.factor(sa_to_repu$indiv)))) the <- rbind.data.frame(the, sa_to_repu[which(sa_to_repu$repunit == sa_to_repu$inferred_repunit),3:5])
	
	hello <- the %>% group_by(repunit) %>% summarise(mean_pp = mean(repu_scaled_like))
	 
	hello
	# A tibble: 5 × 2
	  repunit  mean_pp
	  <chr>      <dbl>
	1 Apua       0.800
	2 Kamehame   0.875
	3 Maui       1.000
	4 Molokai    0.988
	5 Pohue      0.997
	

##### Within the Hawaiian archipelago there is a lot of strong population structure, even among nesting sites separated by small distances (see Horne et al. 2023 https://doi.org/10.1098/rsos.221547), so it isn't much of a surprise to find that each of these reporting units have relatively low missassignment. The Apua and Kamehame nesting populations are only 30-40 km apart and even they have over 80% self-assignment relative to each other.
##### Again, we can thank the sea turtles for having such strict natal philopatry (in both the males and females), which gives us nice discrete population units.
##### Even with our small sample sizes, the population-level signals in the data shine through brightly.

##### But there is an issue. The Molokai and Maui samples are exclusively made up of hatchlings, some of them nestmates, and many non-nestmates are close relatives.
##### So is it the population structure that is driving the apparent divergence or is it the family structures in our samples?

##### Let us see what happens when we take the Molokai and Maui samples out of the data. Does removing these sibling-saturated populations hurt the self-assignment rates?
##### In theory, having sibling pairs in your population sample should inflate self-assignment rates, creating an upward bias (see Östergren et al. 2018, doi: 10.1111/1755-0998.13131), and that would make our power analysis overconfident. 

	   pop3_base_noMOMA <- pop3_base[-31:55,]
	   
	   noMOMA_self_ass <- self_assign(reference = pop3_base_noMOMA, gen_start_col = 5)
	   
	   sa_to_repu <- noMOMA_self_ass %>%
	   group_by(indiv, collection, repunit, inferred_repunit) %>%
	   summarise(repu_scaled_like = sum(scaled_likelihood), .groups = "drop_last")
	   
	   the=NULL
	   
	   for(i in length(levels(as.factor(sa_to_repu$indiv)))) the <- rbind.data.frame(the, sa_to_repu[which(sa_to_repu$repunit == sa_to_repu$inferred_repunit),3:5])
	   hello <- the %>% group_by(repunit) %>% summarise(mean_pp = mean(repu_scaled_like))
	   hello
	   A tibble: 3 × 2
	   repunit mean_pp
	   <chr>     <dbl>
	   EPac      1.000
	   Hawaii    0.965    ### was 0.86 before the samples were removed
	   WPac      1.000
	   
##### Removing the sibling-saturated Molokai and Maui (MOMA) samples actually increased the accuracy instead of hurting it, contrary to expectations, suggesting no upward bias or inflation due to family structures even though we know there are family structures in the data.
##### You see these are extremely small breeding units. Every year on Maui only 0-2 nests are ever laid! There is little or no additional variation to be sampled!!! In other words, in this case, the family structure and the population structure are one in the same.
##### And the other populations are also quite small. Apua maybe has ten females total. Pohue and Kamehame are a little bigger, with about 20 nesting females a piece, though the exact numbers are not precisely known.

##### Unlike the genetic surveys of most populations, where you can only ever hope to sample a small percentage of the total number of individuals, the Hawaii hawksbill data sets represent at least 50% of all breeding females in the wild.

##### So, should we just remove Molokai and Maui from the data set for the sake of assignment accuracy?
##### I would argue against that course of action, because you'd be removing real variation from the data.

##### For the Hawaiian region, none of the subpopulations needed to be combined to boost accuracy, but at times this is necessay, such as in the Western Pacific hawksbill samples.

	> hello
	# A tibble: 7 × 2
	  repunit    mean_pp
	  <chr>        <dbl>
	1 ASamoa      0.497 
	2 Fiji        0.600 
	3 NTerritory  0.447 
	4 PNG         0.254 
	5 Palau       0.0362
	6 Solomon     0.0927
	7 WAustralia  0.0494      ### None of these can stand alone.

##### Above I just said that hawksbills were nice to work with because they have strong natal philopatry and strong population structure that lends itself well to genetic assignment. This is still true, but the Western Pacific populations are diverse and we didn't have the markers or the sample sizes to adequately characterize this region. Also our marker panels were designed on Hawaiian turtles, which we now know have admixture with the East Pacific, so there is probaly some ascertainment bias against West Pacific populations.

##### For the purposes of this study, we can simply combin the repunits for these populations according to their population genetic similarities. The collection field can be left the same. 

	WPac_base$repunit[which(WPac_base$repunit == "ASamoa")] <- "Samoa_Fiji"
	Wpac_base$repunit[which(WPac_base$repunit == "Fiji")] <- "Samoa_Fiji"

##### Now lets assign our mixture samples.

	mix_est_test <- infer_mixture(reference=pop3_base, mixture=mixture_hapSats, gen_start_col=5, reps=9999)
	
##### You'll want to perform this analysis multiple times to ensure consistent results across runs.

##### You should manually enter a different starting seed before each run. Bayesian analyses like Rubias rely on randomization, and having different starting numbers for that randomization can help you evaluate convergence. 

	set.seed(101)
	set.seed(202)
	set.seed(303)
	set.seed(404)
	### and so forth	

##### Once you have your results, you can process the outputs, similar to the self assignment tests.

	rep_indiv_est_test <- mix_est_test$indiv_posteriors %>%
	group_by(mixture_collection, indiv, repunit) %>%
	summarise(rep_pofz = sum(PofZ), .groups="drop_last")
	
##### I have a custom function that I created for summarizing the assignments

	who_izit <- function(x,y) {                                 
	   coll=NULL
	   for(i in which(x$mixture_collection==y)) {
	      coll <- rbind.data.frame(coll, x[i,])
	   }
	   inds <- levels(factor(coll$indiv))
	   for(j in inds) {
	      print(as.data.frame(coll[which(coll$rep_pofz==max(coll$rep_pofz[which(coll$indiv==j)])),]))
	   }
	}
	
##### The two inputs for the function are the rep_indiv_est_test object we just created, and the mixture collection you want assignments from.

	> who_izit(rep_indiv_est_test, "Hawaii")
	  mixture_collection       indiv repunit rep_pofz
	1             Hawaii HH_c_104932    WPac        1
	  mixture_collection       indiv repunit rep_pofz
	1             Hawaii HH_c_104974    EPac        1
	  mixture_collection       indiv repunit rep_pofz
	1             Hawaii HH_c_105003    WPac        1
	  mixture_collection      indiv repunit  rep_pofz
	1             Hawaii Hh_c_10730    EPac 0.9999587
	  mixture_collection       indiv repunit rep_pofz
	1             Hawaii HH_c_158858  Hawaii        1
	  mixture_collection      indiv repunit  rep_pofz
	1             Hawaii HH_c_18824    EPac 0.5715558
	  mixture_collection      indiv repunit rep_pofz
	1             Hawaii Hh_c_18825    WPac        1
	  mixture_collection      indiv repunit  rep_pofz
	1             Hawaii Hh_c_63820    EPac 0.9452603
	  mixture_collection      indiv repunit  rep_pofz
	1             Hawaii Hh_c_72294    EPac 0.8930229
	  mixture_collection      indiv repunit rep_pofz
	1             Hawaii Hh_c_72391    WPac        1
	  mixture_collection     indiv repunit  rep_pofz
	1             Hawaii Hh_c_8593  Hawaii 0.9552438
	  mixture_collection     indiv repunit  rep_pofz
	1             Hawaii HH_c_8594    EPac 0.9577784
	  mixture_collection     indiv repunit rep_pofz
	1             Hawaii HH_c_9059  Hawaii 0.915214
	  mixture_collection      indiv repunit rep_pofz
	1             Hawaii Hh_c_94319    WPac        1
	  mixture_collection      indiv repunit  rep_pofz
	1             Hawaii HH_c_94476    EPac 0.9999969
	
##### This gives you the mixture collection, the individual ID, the most likely baseline repunit assignment, and the posterior probability.

##### If you want to get Z-scores for each assignment, you can get them straight from the output of the assignment. 

	> as.data.frame(mix_est_test$indiv_posteriors[which(mix_est_test$indiv_posteriors$indiv=="Hh_c_18825"),])
	  mixture_collection      indiv repunit collection         PofZ log_likelihood       z_score  n_non_miss_loci n_miss_loci missing_loci
	  1             Hawaii Hh_c_18825  Hawaii     Hawaii 1.313531e-14      -167.4948     -6.3262755             102           0             
	  2             Hawaii Hh_c_18825    WPac       WPac 1.000000e+00      -135.3387     -0.3498184             102           0             
	  3             Hawaii Hh_c_18825    EPac       EPac 2.885760e-09      -155.2351     -3.4942856             102           0             


