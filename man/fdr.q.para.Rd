\name{fdr.q.para}
\alias{fdr.q.para}
\title{
  Parametric tail-area FDR Values, q-values
}
\description{
   Given a vector of p-values, assigns each a q-value using a parametric version of the tail-area FDR estimator of Millstein and Volfson (2013, 2022), which needs no permuted results. With ci = TRUE it also returns confidence limits. By default these assume the tests are independent (od = 1): the over-dispersion parameter cannot be estimated without permuted results, so with correlated tests a larger od must be supplied, or the intervals will be too narrow. fdr.cit does not use this function: it estimates the FDR of every component test, and the omnibus q-value, from permuted results with fdr.od.
}
\usage{
   fdr.q.para( pvals, ci = FALSE, cl = .95, od = 1 )
}

\arguments{
  \item{pvals}{
     Vector of p-values.
}
  \item{ci}{
     If TRUE, also return confidence limits for each q-value (default FALSE).
}
  \item{cl}{
     Confidence level for the limits (default .95).
}
  \item{od}{
     Over-dispersion parameter (default 1, which assumes the tests are independent). Unlike fdr.od, it cannot be estimated here, because there are no permuted results; supply a value of 1 or more when the tests are correlated.
}
}
\details{
  Millstein and Volfson (2013) estimate the tail-area FDR at a threshold t as \eqn{\hat\pi_0 \bar{S}^*/S}{pi0 * S*/S}, where S is the number of observed p-values \eqn{\le t}{<= t}, \eqn{\bar{S}^*}{S*} is the mean of the same count over permuted data sets, and \eqn{\hat\pi_0 = (m - S)/(m - \bar{S}^*)}{pi0 = (m - S)/(m - S*)} estimates the proportion of true null hypotheses among the m tests (see fdr.od). The parametric version replaces the permutation mean \eqn{\bar{S}^*}{S*} by its expectation under uniform null p-values, \eqn{m t}{m*t}, where m is the length of pvals. As in fdr.od, \eqn{\hat\pi_0}{pi0} is constrained to [0.5, 1]. Each p-value is used in turn as the threshold, and, following Storey and Tibshirani (2003), its q-value is the minimum of the FDR estimates at thresholds greater than or equal to it.

  Confidence limits (ci = TRUE) are computed on the log scale as in fdr.od (Millstein and Volfson 2013), \eqn{\log \widehat{FDR} \pm z \sqrt{c (1/S + 1/(m - S))}}{log FDR +/- z sqrt(c (1/S + 1/(m - S)))}, where z is the standard normal quantile for cl and c is od. The variance in fdr.od has two further terms for the sampling error of the permutation count; they are absent here because \eqn{m t}{m*t} is fixed, and they vanish in fdr.od as the number of permutations grows. When a q-value is taken from a larger threshold, its limits are taken from the same threshold, as in fdr.cit, and limits above 1 are set to 1. The limits assume that p-values from true null hypotheses are uniform and, with od = 1, that the tests are independent; with correlated tests they are too narrow unless od is increased, which fdr.od estimates from the permuted results.
}
\value{
  With ci = FALSE, a vector of q-values. With ci = TRUE, a data frame with columns q (the q-values) and q.ll and q.ul (their lower and upper confidence limits).
}
\references{
 Millstein J, Volfson D. 2013. Computationally efficient permutation-based confidence interval estimation for tail-area FDR. Frontiers in Genetics | Statistical Genetics and Methodology 4(179):1-11.

 Millstein J, Battaglin F, Arai H, Zhang W, Jayachandran P, Soni S, Parikh AR, Mancao C, Lenz H-J. 2022. fdrci: FDR confidence interval selection and adjustment for large-scale hypothesis testing. Bioinformatics Advances 2(1):vbac047.

 Storey JD, Tibshirani R. 2003. Statistical significance for genomewide studies. PNAS 100(16):9440-9445.
}
\author{
  Joshua Millstein
}

\examples{
# Sample Size
ss = 100

n.tests = 20
mypvals = rep(NA, n.tests)

for( tst in 1:n.tests ){

	# Errors
	e1 = matrix(rnorm(ss),ncol=1)
	e2 = matrix(rnorm(ss),ncol=1)

	# Simulate genotypes, gene expression, and clinical traits
	L = matrix(rbinom(ss,2,.5),ncol=1)
	G =  matrix(.5*L + e1,ncol=1)
	T =  matrix(.3*G + e2,ncol=1)
	T = ifelse( T > median(T), 1, 0 )

	mypvals[ tst ] = cit.bp(L, G, T)$p_cit
}
fdr.q.para( mypvals )
fdr.q.para( mypvals, ci = TRUE )

}

\keyword{ parametric }
