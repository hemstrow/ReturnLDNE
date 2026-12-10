
#' Calculate effective size within populations
#'
#' @param genotypes PxN numeric matrix containing genotype information where P
#'   is the number of loci and N is the number of individuals.
#' @param chromosome_ids character, default NULL. Vector of chromosome IDs for
#'   each SNP. If NULL, this is assumed to be unknown and bias correction is
#'   used instead. See details.
#' @param populations character, default NULL. Vector of population/sample site
#'   IDs for each individual. If NULL, assumes one sample/population.
#' @param chromosome_lengths numeric vector of chromosome lengths. Order does
#'   not matter. If one number, assumed to be the genome size and 50 chromosomes
#'   assumed. Used for calculating the number of effective chromosomes, see
#'   details.
#' @param confidence_limit numeric, default .95. Confidence limits for effective
#'   size estimates.
#' @param pcrit numeric, default 0.3. Vector of pcrits (minor allele
#'   frequencies) by which to filter the data. 0.3 often returns good Ne
#'   estimates if enough loci remain after filtering.
#' @param nsnps numeric, default 10000. Number of SNPs to use for Ne
#'   calculations. Numbers above 10k rarely improve power but massively increase
#'   computation time. Subsampled after pcrit filtering.
#' @param par numeric, default 1. Number of parallel runs to use, applied
#'   across populations.
#' @param seed numeric, default 42. Seed for random selection of SNPs.
#' @param replace_negatives logical, default TRUE. If TRUE, negative Ne values
#'   and confidence limits will be converted to Inf (too high to estimate).
#'   
#' @export
#' @author William Hemstrom
#' @author Robin Waples
ReturnLDNE <- function(genotypes, chromosome_ids = NULL, populations = NULL, chromosome_lengths, confidence_limit = .95,
                       pcrit = 0.3, nsnps = 10000, par = 1, seed = 42,
                       replace_negatives = TRUE){

  chr_info <- chromosome_ids; rm(chromosome_ids)
  ci <- confidence_limit; rm(confidence_limit)
  C <- chromosome_lengths; rm(chromosome_lengths)
  sn <- genotypes; rm(genotypes)


  #=============sanity checks and setup========
  bias_adjust <- FALSE
  if(is.null(chr_info)){
    chr_info <- paste0("snp", 1:nrow(genotypes))
    cat("Chromosome info per SNP unknown; using bias adjustment.\n")
    bias_adjust <- TRUE
  }

  if(length(C) == 1){
    C <- C/50
    warning("Assuming provided chromosome_lengths is the total genome length and that there are 50 chromosomes.\n")
  } else {
    C <- C/sum(C)
    C <- 1/sum(C^2)
  }

  Z <- ncol(sn)
  colnames(sn) <- 1:Z
  sn <- as.matrix(sn)

  ###
  GetCIs2 <- function(TopR,HMS,df, ci = 0.95) {

    quants <- (1 - ci)/2
    quants <- c(quants, 1 - quants)

    Csqlow <- stats::qchisq(quants[2], df, lower.tail=FALSE)
    Csqhi <- stats::qchisq(quants[1], df, lower.tail=FALSE)
    rsqlo <- df*TopR/Csqhi
    rsqhi <- df*TopR/Csqlow
    rprimelo <- rsqlo-1/(HMS-1)
    rprimehi <- rsqhi- 1/(HMS-1)
    Nelow <- 1/(3*rprimehi)
    Nehi <- 1/(3*rprimelo)

    return(c(Nelow, Nehi))
  } # end function
  ######

  ## --- Function: GetLDNprime() ---
  ## Predicts effective number of independent LD comparisons (n'prime)
  GetLDNprime <- function(SS,N,C,Loci)  {
    p <- 1:3
    ######
    ff <- function(x,p){
      x/(1/p[1]^p[3]+(x/p[2])^p[3])^(1/p[3])}
    ######
    q1 <- c(1.53450230,  0.12518487,  0.06692614, -0.06710636,-0.24470293, -0.01474650)
    q2 <- c(0.52949689,0.12559264,0.61411490,0.24493530,0.50730040,-1.38178677,-0.01697811,-0.03484065)
    q5 <- c(1.2317425, 0.5675758,-0.3671743, 1.2211834, 0.3815077, 0.1881963,-0.6756503 )
    p[1] <- q1[1] + q1[2]*log(C) + q1[3]*log(N) + q1[4]*log(SS) + q1[5]*SS/N + q1[6]*log(C)*log(N)
    p[2] <- q2[1] + q2[2]*log(C) + q2[3]*log(N) + q2[4]*log(SS) + q2[5]*SS/N + q2[6]/C + q2[7]*log(C)*log(N) + q2[8]*log(SS)*log(N)
    p[3] <- q5[1] + q5[2]*log(C) + q5[3]*log(N) + q5[4]*log(SS) + q5[5]*log(C)*log(N) + q5[6]*log(SS)*log(N) + q5[7]*log(C)*log(SS)
    A <- ff(log10(Loci),p)
    Enprime <- 10^A

    #### ensure predicted nprime does not exceed number of pairs of loci
    Enprime <- min(Enprime, Loci*(Loci-1)/2)

    return(Enprime)
  } # end function

  # pulled from psych to avoid a dependency
  pairwiseCount <- function(x, y = NULL, diagonal = TRUE){
    x <- !is.na(x)
    if (is.null(y)) {
      n <- crossprod(x)
    }
    else {
      n <- crossprod(x, !is.na(y))
    }
    if (!diagonal & is.null(y))
      diag(n) <- NA
    return(n)
  }

  ne_func <- function(sn, C, chr_info, ci){
    #####################
    Smatrix <- pairwiseCount(sn)   ## for each pair of loci, # individuals with data for both loci
    Svec <- Smatrix[upper.tri(Smatrix)]
    rsq <- (stats::cor(sn, use = "pairwise.complete.obs"))^2

    # remove things on same CHR
    if(!is.null(chr_info)){
      bad_pairs <- expand.grid(chr_info, chr_info) # this'll be sorted correctly for the matrix since the matrix is symmetric
      bad_pairs <- bad_pairs[,1] == bad_pairs[,2]
      rsq[bad_pairs] <- NA # since NAs are removed later, this works nicely.
    }

    rsqvec <- rsq[upper.tri(rsq)]
    NAs <- is.na(rsqvec)
    rsqvec <- rsqvec[!NAs]  ## remove NAs from both vectors
    Svec2 <- Svec[!NAs]
    HMS <- 1/mean(1/Svec2)  ## harmonic mean sample size per pair of loci

    W <- Svec2^2/sum(Svec2^2)
    Initialmeanrsq <- sum(rsqvec*W)
    Initialrsqprime <- Initialmeanrsq - 1/(HMS-1)
    InitialNehat <- 1/(3*Initialrsqprime)
    capped <- FALSE
    if(InitialNehat >= 10000){
      InitialNehat <- 10000
      capped <- TRUE
      cat("NOTE: Ne estimate > 10,000. Values above this are capped due to estimation uncertainty.\n")
    }
    if(is.infinite(InitialNehat)){ # does the lower bound need to be inf?
      return(c(Inf, Inf, Inf))
    }

    ## Now redo per Peel 2013
    W2 <- Svec2^2/(Svec2 + 3*InitialNehat)^2
    W2 <- W2/sum(W2)
    rsqprime <- rsqvec - 1/(Svec2-1)
    wmeanrsqprime <- sum(W2*rsqprime)
    FinalNehat <- 1/(3*wmeanrsqprime)
    if(FinalNehat >= 10000){
      FinalNehat <- 10000
      if(!capped){
        cat("NOTE: Ne estimate > 10,000. Values above this are capped due to estimation uncertainty.\n")
      }
    }
    if(FinalNehat < 0){ # ask Robin if appropriate -- lower end should be estimatable
      return(c(Inf, FinalNehat, Inf))
    }

    nprimeLD <- GetLDNprime(HMS,FinalNehat,C,ncol(sn))

    TopR <- wmeanrsqprime + 1/(HMS-1)
    df <- nprimeLD
    A <- GetCIs2(TopR,HMS,df, ci)
    return(c(A[1], FinalNehat, A[2]))
  }

  one_iter <- function(sn, pcrit, nsnps, chr_info = NULL, C, ci = 0.95, seed = 42){
    sn <- t(as.matrix(sn))

    X <- matrixStats::colSds(sn, na.rm = TRUE)
    keep_loc <- X > 0
    sn <- sn[, keep_loc, drop = FALSE] ## eliminate loci where all individuals have same genotype (monomorphic, or all hets)
    if(!is.null(chr_info)){chr_info <- chr_info[keep_loc]}

    NewP <- colMeans(sn,na.rm=T)/2

    # MAF filter
    keep_loc <- NewP > pcrit & NewP < (1 - pcrit)
    sn <- sn[, keep_loc, drop = F]
    if(!is.null(chr_info)){chr_info <- chr_info[keep_loc]}


    # sub-sample snps
    set.seed(seed)

    if(nsnps < ncol(sn)){
      samp <- sample(ncol(sn), nsnps, FALSE)
      sn <- sn[, samp, drop = FALSE]
      if(!is.null(chr_info)){
        chr_info <- chr_info[samp]
      }
    }

    # run
    return(ne_func(sn = sn, C = C, ci = ci, chr_info = chr_info))
  }

  #==========run per population=============
  if(is.null(populations)){
    populations <- rep(".base", ncol(sn))
  }
  upops <- unique(populations)

  par <- min(par, parallel::detectCores(), length(unique(populations)))

  cl <- parallel::makePSOCKcluster(par)
  doParallel::registerDoParallel(cl)

  #prepare reporting function

  ntasks <- length(upops)
  # progress <- function(n) cat(sprintf("Job %d out of", n), ntasks, "is complete.\n")
  # opts <- list(progress=progress)

  #loop through each set
  res <- foreach::foreach(q = 1:ntasks,
                          .packages = c("snpR", "data.table")
  ) %dopar% {


    res <- vector("list", length(pcrit))
    samples <- which(populations == upops[q])
    tsn <- sn[,samples]

    for(j in 1:length(pcrit)){
      tne <- one_iter(tsn, pcrit = pcrit[j],
                      nsnps = nsnps,
                      chr_info = chr_info, C = C, ci = ci, seed = seed)
      res[[j]] <- data.table(population = upops[q],
                             pcrit = pcrit[j],
                             Ne = tne[2],
                             lCI = tne[1],
                             uCI = tne[3])
    }

    res
  }
  parallel::stopCluster(cl)


  #=======summarize========
  res <- unlist(res, recursive = FALSE)
  res <- rbindlist(res)

  if(replace_negatives){
    res[Ne < 0, Ne := Inf]
    res[lCI < 0, lCI := Inf]
    res[uCI < 0, uCI := Inf]
  }

  return(res)
}
