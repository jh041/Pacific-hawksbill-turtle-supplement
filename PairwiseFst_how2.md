## Starting with genepop formatted genotypes (.gen), this document will cover pairwise Fst estimation for the Pacific hawksbill turtle data

### For this exercise the package [diveRsity](https://rdrr.io/cran/diveRsity/f/) installed in R is required.  

##### Diversity is an older package, so installing it in R takes a little work. I managed to install it in R 4.6.1 using the following commands...

	install.packages(c("Rcpp", "RcppArmadillo"))
	
	install.packages("qgraph")
	
	install.packages("https://cran.r-project.org/src/contrib/Archive/diveRsity/diveRsity_1.9.90.tar.gz", repos = NULL, type = "source")
	
	library(diveRsity)

##### We'll be using the Pacific Hawsbill baseline data in popgen format (PacHawk_baseline.gen and PacHawk_baseline_repunits.gen). These files are available on Github in the same directory as this document. The first keeps population samples separate, except for Vanuatu, which contains only a single individual. Vanuatu has been grouped with the Solomon islands, the two archipelagos being relatively nearby and genetically similar. The second genepop file organizes the samples by the repunits used for genetic assignment, and groups multple Western Pacific sampling locations together.

##### DiveRsity functions call the data from a file, so there's no importing first.

	pwise <- fastDivPart(infile="PacHawk_baseline.gen", outfile=NULL, fst=T, pairwise=T, bs_pairwise=T, boots=999, plot=F)
	repunit_pwise <- fastDivPart(infile="PacHawk_baseline_repunits.gen", outfile=NULL, fst=T, pairwise=T, bs_pairwise=T, boots=999, plot=F)

	pw_fst <- pwise$pairwise$thetaWC

	row.names(pw_fst) <- c("AP","AS","EC","FJ","KA","MA","MO","NT","NG","PG","PL","PO","SL+VN","WA")
	colnames(pw_fst) <- c("AP","AS","EC","FJ","KA","MA","MO","NT","NG","PG","PL","PO","SL+VN","WA")

	> pw_fst
	              AP         AS         EC         FJ         KA        MA        MO         NT         NG           PG         PL        PO      SL+VN WA
	AP            NA         NA         NA         NA         NA        NA        NA         NA         NA           NA         NA        NA         NA NA
	AS    0.18407570         NA         NA         NA         NA        NA        NA         NA         NA           NA         NA        NA         NA NA
	EC    0.08683599 0.14533191         NA         NA         NA        NA        NA         NA         NA           NA         NA        NA         NA NA
	FJ    0.19336838 0.06123157 0.14351959         NA         NA        NA        NA         NA         NA           NA         NA        NA         NA NA
	KA    0.10241800 0.13116291 0.10396309 0.13043981         NA        NA        NA         NA         NA           NA         NA        NA         NA NA
	MA    0.21648316 0.24262121 0.18123842 0.24586824 0.18637979        NA        NA         NA         NA           NA         NA        NA         NA NA
	MO    0.30641946 0.29771215 0.26227187 0.30540082 0.27036348 0.1661268        NA         NA         NA           NA         NA        NA         NA NA
	NT    0.14843478 0.08348603 0.12187312 0.08933630 0.12261395 0.2385006 0.3300442         NA         NA           NA         NA        NA         NA NA
	NG    0.06482116 0.09942559 0.03234307 0.11260386 0.06786397 0.1776069 0.2297418 0.10028287         NA           NA         NA        NA         NA NA
	PG    0.13194990 0.02975172 0.10127806 0.02234436 0.10293993 0.2159956 0.2680973 0.02349792 0.09691067           NA         NA        NA         NA NA
	PL    0.20617235 0.09567882 0.11922895 0.11614670 0.14978367 0.2599541 0.4007310 0.07151060 0.12855302  0.059804416         NA        NA         NA NA
	PO    0.09020721 0.13127589 0.10486051 0.14105265 0.07936286 0.1942858 0.2507047 0.10928208 0.07376120  0.096150045 0.13950940        NA         NA NA
	SL+VN 0.13745378 0.04022293 0.10853700 0.03191110 0.09310001 0.2040806 0.2778766 0.02147747 0.09202799 -0.009346114 0.03767215 0.1033989         NA NA
	WA    0.17658979 0.05074041 0.12316338 0.09379519 0.09965450 0.2304887 0.3127877 0.01137333 0.10161735  0.017502738 0.03665779 0.1193620 0.02725795 NA

##### The lower and upper confidence intervals can be viewed like this...

	> head(pwise$bs_pairwise$thetaWC)
	                              actual      mean    BC_mean Lower_95%CI Upper_95%CI BC_Lower_95%CI BC_Upper_95%CI
	AP_190812, vs. AS_102735, 0.18407570 0.2637932 0.18407570   0.1855131   0.3564443     0.10579560      0.2767269
	AP_190812, vs. EC_102265, 0.08683599 0.1705666 0.08683599   0.1065520   0.2646888     0.02282132      0.1809582
	AP_190812, vs. FJ_159454, 0.19336838 0.2739745 0.19336838   0.2009497   0.3766611     0.12034353      0.2960549
	AP_190812, vs. KA_190819, 0.10241800 0.1706727 0.10241800   0.1003416   0.2640540     0.03208688      0.1957992
	AP_190812, vs. MA_201483, 0.21648316 0.2573946 0.21648316   0.2211483   0.3057176     0.18023682      0.2648061
	AP_190812, vs. MO_200686, 0.30641946 0.3541556 0.30641946   0.2990742   0.4225401     0.25133802      0.3748040

##### BC stands for bias corrected, which here is a method that counteracts bias stemming from the bootstrapping process itself.
##### Each population is represented by the name of the first sample in the genepop file.

##### You can convert on of the columns in the table to a half matrix using this function...

	> pairwise_half_matrix <- function(df, value_col = "actual", lower = TRUE, diag_val = NA) {
	+   if (is.numeric(value_col)) {
	+     if (value_col < 1 || value_col > ncol(df)) stop("value_col out of range: data have ", ncol(df), " columns")
	+   } else if (!value_col %in% colnames(df)) {
	+     stop("Column not found: ", value_col)
	+   }
	+ 
	+   labs <- sub(",\\s*$", "", rownames(df))
	+   parts <- strsplit(labs, ",\\s*vs\\.\\s*")
	+   p1 <- trimws(sapply(parts, `[`, 1))
	+   p2 <- trimws(sapply(parts, `[`, 2))
	+ 
	+   pops <- sort(unique(c(p1, p2)))
	+   m <- matrix(NA_real_, length(pops), length(pops), dimnames = list(pops, pops))
	+ 
	+   vals <- as.numeric(df[, value_col])
	+   i <- match(p1, pops)
	+   j <- match(p2, pops)
	+   r <- if (lower) pmax(i, j) else pmin(i, j)
	+   c <- if (lower) pmin(i, j) else pmax(i, j)
	+   m[cbind(r, c)] <- vals
	+   diag(m) <- diag_val
	+   m
	+ }
	
	> Fst_loCI <- pairwise_half_matrix(x, "BC_Lower_95%CI")
	
	> dim(Fst_loCI)
	[1] 14 14
	> Fst_loCI
	           AP           AS           EC           FJ          KA        MA        MO         NG          NT          PG          PL         PO          SL        WA
	AP         NA           NA           NA           NA          NA        NA        NA         NA          NA          NA          NA         NA          NA        NA
	AS 0.10579560           NA           NA           NA          NA        NA        NA         NA          NA          NA          NA         NA          NA        NA
	EC 0.02282132  0.073026590           NA           NA          NA        NA        NA         NA          NA          NA          NA         NA          NA        NA
	FJ 0.12034353 -0.023139816  0.076847945           NA          NA        NA        NA         NA          NA          NA          NA         NA          NA        NA
	KA 0.03208688  0.066411294  0.042265401  0.066835275          NA        NA        NA         NA          NA          NA          NA         NA          NA        NA
	MA 0.18023682  0.209316870  0.149766300  0.212951073 0.153766684        NA        NA         NA          NA          NA          NA         NA          NA        NA
	MO 0.25133802  0.239326957  0.206230752  0.254311673 0.218224150 0.1283311        NA         NA          NA          NA          NA         NA          NA        NA
	NG 0.02154821  0.056695451 -0.007596456  0.068998268 0.030479306 0.1598305 0.1922858         NA          NA          NA          NA         NA          NA        NA
	NT 0.07061544 -0.004778764  0.049241279  0.002292169 0.052168311 0.1968817 0.2657512 0.05002445          NA          NA          NA         NA          NA        NA
	PG 0.08057922 -0.028241088  0.052824742 -0.039112216 0.050566141 0.1870355 0.2239562 0.06385511 -0.04444601          NA          NA         NA          NA        NA
	PL 0.11146870 -0.051386839  0.001922040 -0.024378750 0.037289292 0.1945562 0.3195312 0.05482629 -0.11473303 -0.03513573          NA         NA          NA        NA
	PO 0.04713212  0.089095574  0.067068640  0.101604608 0.045958388 0.1791238 0.2192836 0.05274738  0.06261966  0.06284188  0.07358398         NA          NA        NA
	SL 0.07718403 -0.021484404  0.056461150 -0.026590464 0.044519952 0.1725184 0.2303731 0.05539138 -0.05226783 -0.05377757 -0.07450992 0.07024891          NA        NA
	WA 0.07498358 -0.081979223  0.018970039 -0.025132239 0.003957826 0.1730684 0.2257655 0.02938839 -0.15044246 -0.07378528 -0.20767523 0.05657051 -0.07906053        NA

##### diveRsity also does Jost's D and Gst estimates of population differentiation in the same fastDivPart() output.

##### Now I'm going to repeat this process to examine the pairwise repunit Fst values.

	> repu_pw_fst <- repunit_pwise$pairwise$thetaWC
	
	> dim(repu_pw_fst)
	[1] 10 10
	> row.names(repu_pw_fst) <- c("ASFJ","AP","KA","MA","MO","PO","NG","EC","PGPLSLVN","NTWA")
	> colnames(repu_pw_fst) <- c("ASFJ","AP","KA","MA","MO","PO","NG","EC","PGPLSLVN","NTWA")
	> 
	> repu_pw_fst
	               ASFJ         AP         KA        MA        MO         PO         NG         EC   PGPLSLVN NTWA
	ASFJ             NA         NA         NA        NA        NA         NA         NA         NA         NA   NA
	AP       0.13460104         NA         NA        NA        NA         NA         NA         NA         NA   NA
	KA       0.11217099 0.18941859         NA        NA        NA         NA         NA         NA         NA   NA
	MA       0.20916467 0.19885662 0.17977058        NA        NA         NA         NA         NA         NA   NA
	MO       0.24143696 0.28818401 0.26530163 0.1753724        NA         NA         NA         NA         NA   NA
	PO       0.11670550 0.08198455 0.10820407 0.1854700 0.2332384         NA         NA         NA         NA   NA
	NG       0.08726381 0.06041103 0.07698643 0.1596667 0.2090554 0.07409155         NA         NA         NA   NA
	EC       0.11581818 0.07248348 0.11878683 0.1733435 0.2395372 0.10770393 0.03033309         NA         NA   NA
	PGPLSLVN 0.02013006 0.10991882 0.10297564 0.1888973 0.2321735 0.08969740 0.08896866 0.09739211         NA   NA
	NTWA     0.05468748 0.12467808 0.11564862 0.2183063 0.2719854 0.11264978 0.10443467 0.11483922 0.02339331   NA

	repu_Fst_loCI <- pairwise_half_matrix(repunit_pwise$bs_pairwise$thetaWC, "BC_Lower_95%CI")

##### Got to be careful here. Turns out the pairwise_half_matrix() function reordered the populations!!!!

	repu_Fst_loCI
	                   AP        ASFJ           EC         KA        MA        MO         NG        NTWA   PGPLSLVN        PO
	AP                 NA          NA           NA         NA        NA        NA         NA          NA         NA        NA
	ASFJ      0.073615193          NA           NA         NA        NA        NA         NA          NA         NA        NA
	EC       -0.001977962  0.06604154           NA         NA        NA        NA         NA          NA         NA        NA
	KA        0.104383964  0.05532032  0.047073690         NA        NA        NA         NA          NA         NA        NA
	MA        0.155871468  0.18520783  0.142762917 0.13898517        NA        NA         NA          NA         NA        NA
	MO        0.227617033  0.20449710  0.182872584 0.21220273 0.1380231        NA         NA          NA         NA        NA
	NG        0.012715976  0.05721522 -0.008404774 0.03071439 0.1417921 0.1715490         NA          NA         NA        NA
	NTWA      0.052361622  0.01453567  0.062892617 0.04365515 0.1872471 0.2256549 0.07112391          NA         NA        NA
	PGPLSLVN  0.061402244 -0.00313835  0.062902075 0.05366670 0.1702764 0.2020698 0.06687800 -0.01031950         NA        NA
	PO        0.038679977  0.09158267  0.070526838 0.06778292 0.1698619 0.2029137 0.05221714  0.07969019 0.07084703        NA

##### Conventionally, if the lower 95% confidence interval is below zero, you'd consider that statistically unsupported.
##### However, it is also important to look at the upper 95% C.I. because if you're mean Fst value is closer to the upper limit then it means that the bulk of the data favors structure.

	repu_Fst_hiCI <- pairwise_half_matrix(repunit_pwise$bs_pairwise$thetaWC, "BC_Upper_95%CI")
	
	repu_Fst_hiCI
	                 AP       ASFJ        EC        KA        MA        MO        NG       NTWA  PGPLSLVN        PO
	AP               NA         NA        NA        NA        NA        NA        NA         NA        NA        NA
	ASFJ      0.2192635         NA        NA        NA        NA        NA        NA         NA        NA        NA
	EC        0.1796598 0.18701960        NA        NA        NA        NA        NA         NA        NA        NA
	KA        0.2732985 0.18035477 0.2143078        NA        NA        NA        NA         NA        NA        NA
	MA        0.2679993 0.24115078 0.2237641 0.2317422        NA        NA        NA         NA        NA        NA
	MO        0.3670295 0.28562183 0.3131550 0.3326264 0.2206537        NA        NA         NA        NA        NA
	NG        0.1271987 0.12835502 0.0949304 0.1389650 0.1863702 0.2558550        NA         NA        NA        NA
	NTWA      0.2198171 0.11355968 0.2026961 0.1957039 0.2656376 0.3377726 0.1562511         NA        NA        NA
	PGPLSLVN  0.1786340 0.05329501 0.1515122 0.1614367 0.2138917 0.2714693 0.1185955 0.07414797        NA        NA
	PO        0.1458630 0.14948136 0.1640130 0.1591354 0.2093205 0.2688580 0.1024905 0.16079422 0.1142902        NA
	
##### So, for example, AP (Apua, Hawaii) has a negative lower confidence interval with EC (Ecuador), even though these two populations are in different genetic regions.
##### But if we look at the spread of the lower, mean, and upper Fst values we get: -0.00197, 0.134601, 0.179659
##### So the difference between mean and upper values is only about 0.045, while the difference between the mean and the lower value is over 0.13
##### So the best interpretation of this data is that the mean value is closer to the counter null hypothesis represented by the upper C.I. and we accept statistically supported population structure.

##### In contrast, if we look at the values of NTWA and PGPLSLVN, in the same region, we get the following spread: -0.010319, 0.023393, 0.074147
##### In this case, we accept a null hypothesis of no structure, because the mean value is closer to the negative lower confidence interval than to the upper one.

##### Overall, the pairwise Fst values indicate structure between the three regions (Western Pacific, Eastern Pacific, and Hawaii) and structure within the Hawaiian region only.

##### Interestingly, if you run this same analysis through a program that calculates p-values instead of confidence intervals, like GenoDive, every pairwise comparison is highly signficant...

	GenoDive 3.06, 2026-11-28 05:08:29 +0000
	Pairwise Differentiation.
	File: PacHawk_baseline_repunits.gen

	– Values of F_st for all pairs of populations:

	Statistic	ASFJ	   AP	   KA	   MA	   MO	   PO	   NG	   EC	PGPLSLVN NTWA
	ASFJ      	--	    0.166	0.112	0.209	0.241	0.117	0.087	0.116	0.020	0.055
	AP      	0.166	--	    0.102	0.216	0.306	0.090	0.065	0.087	0.134	0.155
	KA      	0.112	0.102	--	    0.186	0.270	0.079	0.068	0.104	0.098	0.110
	MA      	0.209	0.216	0.186	--	    0.175	0.185	0.160	0.173	0.189	0.218
	MO      	0.241	0.306	0.270	0.175	--	    0.233	0.209	0.240	0.232	0.272
	Po      	0.117	0.090	0.079	0.185	0.233	--	    0.074	0.108	0.090	0.113
	NG      	0.087	0.065	0.068	0.160	0.209	0.074	--	    0.030	0.089	0.104
	EC      	0.116	0.087	0.104	0.173	0.240	0.108	0.030	--	    0.097	0.115
	PGPLSLVN   	0.020	0.134	0.098	0.189	0.232	0.090	0.089	0.097	--	    0.023
	NTWA      	0.055	0.155	0.110	0.218	0.272	0.113	0.104	0.115	0.023	--


	– p-values for all pairs of populations:

	p-values	ASFJ	   AP	   KA	   MA	   MO	   PO	   NG	   EC	PGPLSLVN NTWA
	ASFJ      	--	    0.001	0.001	0.001	0.001	0.001	0.001	0.001	0.001	0.001
	AP      	0.001	--	    0.001	0.001	0.001	0.001	0.001	0.005	0.001	0.002
	KA      	0.001	0.001	--	    0.001	0.001	0.001	0.001	0.001	0.001	0.001
	MA      	0.001	0.001	0.001	--	    0.001	0.001	0.001	0.001	0.001	0.001
	MO      	0.001	0.001	0.001	0.001	--	    0.001	0.001	0.001	0.001	0.001
	Po      	0.001	0.001	0.001	0.001	0.001	--	    0.001	0.001	0.001	0.001
	NG      	0.001	0.001	0.001	0.001	0.001	0.001	--	    0.001	0.001	0.001
	EC      	0.001	0.005	0.001	0.001	0.001	0.001	0.001	--	    0.001	0.001
	PGPLSLVN   	0.001	0.001	0.001	0.001	0.001	0.001	0.001	0.001	--	    0.001
	NTWA      	0.001	0.002	0.001	0.001	0.001	0.001	0.001	0.001	0.001	--


##### This pattern is the same regardless of where you use Fst, Jost's D, or one of the Gst statistics.

##### So... which measure of statistical uncertainty do you trust more?

##### One last thing: I want to show you how to perform a principal coordinates analysis on pairwise Fst values in R and plot the results in two dimensions.

##### For this you'll need the R package ape, which is well maintained and easy to install.

	### Make the half matrix a full matrix
	
	pw_fst[upper.tri(pw_fst)] = t(pw_fst)[upper.tri(pw_fst)]
	
	### Replace the diagonal NA values with zeros
	
	pw_fst[which(is.na(pw_fst))] <- 0
	
	### Load the ape library and run the analysis
	
	library(ape)

	fst.pcoa <- pcoa(pw_fst)
	
	### Then plot
	
	biplot(fst.pcoa, plot.axes=c(1,2), dir.axis1=1, dir.axis2=1, rn=NULL)
	
	### And that's it!
