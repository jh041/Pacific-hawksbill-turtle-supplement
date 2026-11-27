## Starting with FSTAT formatted genotypes (.dat), this document will cover discriminant analysis of principal components for Pacific hawksbill turtles

### For this exercise the package [adegenet](https://github.com/thibautjombart/adegenet/wiki) installed in R is required.  

##### First, import the .dat formated data into R. This data file can be found in the same directory as the current document. 

	mhapSats <- read.table("PacH_baseline.dat", header=F, row.names=1)

##### This is what these data look like...

	> mhapSats[1:5,1:5]
	               V2      V3      V4      V5      V6
	AP_190812 002/003 001/001 001/002 001/001 001/003
	AP_190813 003/003 001/001 002/001 001/001 003/004
	AP_190814 003/003 001/001 002/002 001/001 001/004
	AP_190815 003/003 001/001 001/002 001/001 001/003
	AP_207725 003/002 001/001 003/002 001/001 001/003

##### We also need a vector of population identifiers.

	pops <- c("AP","AP","AP","AP","AP",
	"AS","AS","AS","AS","AS","AS",
	"EC","EC","EC","EC","EC","EC",
	"FJ","FJ","FJ","FJ","FJ",
	"KA","KA","KA","KA","KA","KA","KA","KA",
	"MA","MA","MA","MA","MA","MA","MA","MA","MA","MA","MA","MA","MA","MA","MA","MA","MA",
	"MO","MO","MO","MO","MO","MO","MO","MO",
	"NG","NG","NG","NG","NG","NG","NG","NG","NG","NG","NG","NG","NG","NG","NG",
	"NT","NT","NT","NT",
	"PG","PG","PG","PG","PG","PG","PG","PG",
	"PL","PL",
	"PO","PO","PO","PO","PO","PO","PO","PO","PO","PO","PO","PO","PO","PO","PO","PO","PO","PO",
	"SL","SL","SL","SL","SL","SL",
	"VN",
	"WA","WA","WA")

##### Now we can convert our data frame of genotypes into a genind object which is the native format for adegent

	PHawk_baseline <- df2genind(mhapSats, ploidy=2, ncode=3, sep="/", NA.char="000", pop=factor(pops))

	> PHawk_baseline
	/// GENIND OBJECT /////////
	
	 // 112 individuals; 102 loci; 500 alleles; size: 323.9 Kb
	 
	 // Basic content
	   @tab:  112 x 500 matrix of allele counts
	   @loc.n.all: number of alleles per locus (range: 2-19)
	   @loc.fac: locus factor for the 500 columns of @tab
	   @all.names: list of allele names for each locus
	   @ploidy: ploidy of each individual  (range: 2-2)
	   @type:  codom
	   @call: df2genind(X = mhapSats, sep = "/", ncode = 3, pop = factor(pops), 
	    NA.char = "000", ploidy = 2)
		
	 // Optional content
	   @pop: population of each individual (group size range: 1-18)
	   
	> HI_baseline@pop
	    [1] AP AP AP AP AP KA KA KA KA KA KA KA KA MA MA MA MA MA MA MA MA MA MA MA MA
	   [26] MA MA MA MA MA MO MO MO MO MO MO MO MO PO PO PO PO PO PO PO PO PO PO PO PO
	   [51] PO PO PO PO PO PO
	   Levels: AP KA MA MO PO
	
	> HI_baseline@tab[1:5,1:5]
	             V2.002 V2.003 V2.004 V2.005 V2.001
	   AP_190812      1      1      0      0      0
	   AP_190813      0      2      0      0      0
	   AP_190814      0      2      0      0      0
	   AP_190815      0      2      0      0      0
	   AP_207725      1      1      0      0      0

##### DAPC is already well documented on the adegenet site, so here we will be focusing on the specific code that was used for the Pacific hawksbill data set, plotting, and exploring various outputs that didn't make it into the paper. Specifically, we'll be looking at the Molokai and Maui populations, which were saturated with sibling sampels and family structures, and we are going to see how removing some of these individuals impacts, or does not impact, outcomes.


##### One thing you will need to do is use DAPC's built in cross validation methods to make sure you're not overfitting the analysis to your data.
##### These methods are finicky about missing data values, and I have often found that I need to replace missing data.
##### The function below replaces NA values with mean allele count values. This is the recommended method for replacement, according to Jombart, the creator of adegenet. 

	f1 <- function(vec) {
	   m <- mean(vec, na.rm=TRUE)
	   vec[is.na(vec)] <- m
	   return(vec)
	}
	
	PHawkY <- f1(PHawk_baseline@tab)

##### Now proceed to use the x-validation method

	PHawk.xval <- xvalDapc(PHawkY, PHawk_baseline@pop, n.pca.max=100, training.set=0.3, result='groupMean', center=TRUE, scale=FALSE, n.pca=NULL, n.rep=99, xval.plot=T)

##### This output will tell you the optimal number of PCs to retain as predictors, maximizing discrimination while avoiding an overfit.

	PHawk.xval$`Number of PCs Achieving Lowest MSE`
	[1] "10"
	
##### In this case, 10 PCs represent about 40% of the conserved variance in the data set. 

##### One thing to note about DAPC is that it was originally designed for genotype datasets with tens of loci, and was a tool for maximizing between-group genetic variation while minimizing within group variation, giving the best separation of the population genetic variation possible.
##### DAPC is overpowered by design, which is why you wouldn't use it for larger genome-wide sets of markers that already have a lot of power--the amount of unconstrained variance that you'd use for those data sets would be a tiny portion of what is available, and a little pointless.
##### My rule is that any data set where you'd only want to keep less than 30-40% of the constrained variation in a DAPC analysis, probably doesn't need DAPC.
##### On the other hand, if you have a small data set, with ten msats or less, then it would be nearly impossible to overfit the data and you likely don't need to bother with cross validation.

##### The xvalDapc() function runs the DAPC analysis many times, so you don't need to redo DAPC after it tells you how many PCs you need to retain.
##### From the PHawk.xval object you can pull your optimized DAPC output.

	 PHawk.dapc <- PHawk.xval[[7]]
	 
	 PHawk.dapc
	 $n.pca: 10 first PCs of PCA used
	 $n.da: 10 discriminant functions saved
	 $var (proportion of conserved variance): 0.402
	 
##### And now you can plot the results. This is how I do it...

	### Make a palette with one color for each population unit in the data 

	PHawk_baseline@pop
	Levels: AP AS EC FJ KA MA MO NG NT PG PL PO SL VN WA

	Pal <- colorRampPalette(c("plum3","turquoise3","firebrick3","skyblue","magenta","purple","orchid","tomato","limegreen","aquamarine3","dodgerblue2","violetred","slateblue","steelblue","forestgreen"))

	### Then use the scatter() function to plot
 
	scatter(PHawk.dapc, col=transp(Pal(15)), cstar=0, scree.da=T, clab=0, cex=1, solid=0.4, bg="white", leg=TRUE, posi.da="bottomleft", posi.leg="topleft",pch=19, scree.pca=T, posi.pca="bottomright")

##### We'll revisit plotting agian in a minute. But first I want to subset our data just for the Hawaii region, so we can do a DAPC analysis just for Hawaiian subpopulations.

	HI_baseline <- PHawk_baseline[c(1:5,23:55,85:102),]
	
##### Following the instructions above, we could do a regional DAPC for Hawaii, but what I really want to get to is an exploratory analysis of Maui and Molokai that I mentioned above.

##### The Maui and Molokai samples are all hatchlings, and the reviewers for this paper wanted to know how removing sibling pairs would affect results.
##### This actually was not easy to do, becuase these are small populations and there was high relatedness among many clutches. Maui only has 0-2 nests laid per year, and the Molokai nesting site is hard to access.
##### The best way to verify if family level-structures in the data are driving population divergence, is to isolate these samples individually, in multiple DAPC analyses, and see how they perform.

	MA1_baseline <- HI_baseline[-c(15:20,22:30,32:38),]
	MA2_baseline <- HI_baseline[-c(14,16:21,23:31,33:38),]
	MA3_baseline <- HI_baseline[-c(14:15,17:22,24:32,34:38),]
	MA4_baseline <- HI_baseline[-c(14:16,18:24,26:33,35:38),]
	MA5_baseline <- HI_baseline[-c(14:17,19:25,27:34,36:38),]

##### I've created five data sets, each with two unique samples from Maui (two main families in this population, one from each), and one unique sample from Molokai.
##### If these samples are positioned near the other Hawaiian populaitions in multivariate space, then we'll know that family-level structures were causing the strong population differentiation of Maui and Molokai.
##### But if these unique samples maintain their own quadrants of multivariate space, without any other sibling samples to cluster around them, that will show that there is real population-level differentiation.

	MA1_DAPC <- dapc(MA1_baseline)
	Choose the number PCs to retain (>=1): 10
	Choose the number discriminant functions to retain (>=1): 2
	
	MA2_DAPC <- dapc(MA2_baseline)
	Choose the number PCs to retain (>=1): 10
	Choose the number discriminant functions to retain (>=1): 2
	
	MA3_DAPC <- dapc(MA3_baseline)
	Choose the number PCs to retain (>=1): 10
	Choose the number discriminant functions to retain (>=1): 2
	
	MA4_DAPC <- dapc(MA4_baseline)
	Choose the number PCs to retain (>=1): 10
	Choose the number discriminant functions to retain (>=1): 2
	
	MA5_DAPC <- dapc(MA5_baseline)
	Choose the number PCs to retain (>=1): 10
	Choose the number discriminant functions to retain (>=1): 2

##### Now time to plot

	HI_Pal <- colorRampPalette(c("salmon","magenta","purple","orchid","violetred"))
	
	scatter(MA1_DAPC, col=transp(HI_Pal(5)), cstar=0, scree.da=T, clab=0, cex=1, solid=0.7, bg="white", leg=TRUE, posi.da="topleft", posi.leg="topright",pch=21:25, scree.pca=T, posi.pca="bottomleft")
	
![Round 1](https://github.com/jh041/Pacific-hawksbill-turtle-supplement/blob/main/images/MA1_DAPC-1.png)

	scatter(MA2_DAPC, col=transp(HI_Pal(5)), cstar=0, scree.da=T, clab=0, cex=1, solid=0.7, bg="white", leg=TRUE, posi.da="topleft", posi.leg="topright",pch=21:25, scree.pca=T, posi.pca="bottomleft")
	
![Round 2](https://github.com/jh041/Pacific-hawksbill-turtle-supplement/blob/main/images/MA2_DAPC-1.png)	
	
	scatter(MA3_DAPC, col=transp(HI_Pal(5)), cstar=0, scree.da=T, clab=0, cex=1, solid=0.7, bg="white", leg=TRUE, posi.da="topleft", posi.leg="topright",pch=21:25, scree.pca=T, posi.pca="bottomleft")
	
![Round 3](https://github.com/jh041/Pacific-hawksbill-turtle-supplement/blob/main/images/MA3_DAPC-1.png)	
	
	scatter(MA4_DAPC, col=transp(HI_Pal(5)), cstar=0, scree.da=T, clab=0, cex=1, solid=0.7, bg="white", leg=TRUE, posi.da="topleft", posi.leg="topright",pch=21:25, scree.pca=T, posi.pca="bottomleft")
	
![Round 4](https://github.com/jh041/Pacific-hawksbill-turtle-supplement/blob/main/images/MA4_DAPC-1.png)
	
	scatter(MA5_DAPC, col=transp(HI_Pal(5)), cstar=0, scree.da=T, clab=0, cex=1, solid=0.7, bg="white", leg=TRUE, posi.da="topleft", posi.leg="topright",pch=21:25, scree.pca=T, posi.pca="bottomleft")
	
![Round 5](https://github.com/jh041/Pacific-hawksbill-turtle-supplement/blob/main/images/MA5_DAPC-1.png)	

##### There is some inconsistency across these runs, but they all have one thing in common--the greatest variation, represented by the first DA Eigenvalue, and portrayed along the horizontal axis, is what separates Maui and Molokai from the other Hawaiian nesting populations. This is in line with the original DAPC analysis from the paper (Fig. 3) and is the pattern we care about most. This shows that the population differentiation of Maui and Molokai is real, and not an artifact of sibling saturation.

##### It would also be accurate to say that the population structure and family structure are one in the same for these tiny breeding groups. As Weir and Goudet (2017, https://doi.org/10.1534/genetics.116.189424) point out, population structure and genetic relatedness are merely different characterizations of the same underlying pedigrees, and that the unequal distribution of relatedness among populations is what results in population structure.

