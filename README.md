# PeriodFinder
This is a Java library for computing periodograms of unevenly sampled astronomical data.

Authors : Yassine Damerdji^{1,2} - Éric Gosset^2 - Amina Boulkaboul^3 - Amel Benali^3 - Rayane Djouadi^4 - Dalel Aberkane^4 - Nicolas Leclerc^5

          1 : https://crma.dz/
          2 : https://www.uliege.be
          3 : https://www.craag.dz/
          4 : https://www.usthb.dz/
          5 : https://observatoiredeparis.psl.eu

This package includes the following algorithms:

1) A generalisation of the least square periodogram \chi^2(frequency). For every trial frequency, we fit in least square sence:
   observation_i = \sum_{j = 0}^m {a_j cos(2 \pi j frequency_ time_i) + b_j sin(2 \pi j frequency_ time_i)}
   The case (m = 1) corresponds to the GLS periodogram, proposed by Heck, A.; Manfroid, J.; Mersch, G., 1985A%26AS...59...63H,
   then reinvented by Zechmeister and Kürster 2009A%26A...496..577Z. The Lomb-Scargle original version was missing a mean term making it biased.
   
2) This is an iterative (1) fit   : we successively increase m and compare the obtained \chi^2 using F-Tests. We select the highest m for which
   the fit is significantly better than the previous smaller values of m.
   This algorithm is more suitable for detached eclipsing binary light curves for which the fit requires a large value of m.
   The test statistic is an unnormalized F-variable whose degrees of freedom vary across peaks.

3) Similar to (2) except that we stop at the smallest value of m for which the fit is significantly better than smaller values of m.
   This algorithm is more suitable for pulsating star light curves.
   The test statistic is an unnormalized F-variable whose degrees of freedom vary across peaks.

4) The Semi Keplerian periodogram : Damerdji et al. 2026 (https://arxiv.org/pdf/2612.07386)
   This algorithm is designed for radial velocity curves of spectroscopic binary stars.
   
4) Analysis of Variance           : Schwarzenberg-Czerny 1989MNRAS.241..153S
   For every trial frequence, we split the phase folded curve into m_phase_bins and compute a ratio of independant variances. 
   The statistics of the peridogram follows an F-distrubtion.
   
5) Conditional Entropy            : Graham et al. 2013MNRAS.434.3423G
   For every trial frequence, we split the phase folded curve into m_phase_bins and m_flux_bins and compute the conditional entropy.
   
6) String length                  : Stetson 1996PASP..108..851S (the weighting is slightly different than in Stetson's original paper)
   This is a more robust version of the string length periodogram originally proposed by Lafler and Kinmann 1965.

There are 3 functionalities for each algorithm:

1) Compute the periodogram on a regular grid of frequencies.

2) Compute the False Alarm distribution function using white noise realisations on the time sampling of the observations.

3) Compute the False Alarm distribution function by shuffling the observations. For a set of N observations, we apply N-1 circular permutations 
   of the observations followed by a swap of the first and the middle observations.

This package supports both single-thread and multi-threads processing.
The Jar file has been compiled with Java OpenJDK-11. To compile with another java version, adapt the compilation script "PeriodFinderJava/makeJar.sh".

The repository includes two demonstations (Demo directory) in Jupyter(python), MATLAB and GNU Octave:

1) A comparison of different periodograms applied to the TESS light curve of a detached eclipsing binary star.

2) A comparison between the least squares periodograms applied to the Gaia radial velocity curve of Gaia BH2.

The demonstations have been tested with python-3.14, MATLAB 2023b and GNU Octave 11.1.0

Citation : Users of this package are kindly requested to cite both the reference paper corresponding to the algorithm used and this Java package.
