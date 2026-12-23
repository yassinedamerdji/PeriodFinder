# PeriodFinder
This is a Java library for computing periodograms of astronomical data (unevenly sampled observations).

Authors : Yassine Damerdji - Amina Boulkaboul - Amel Benali - Rayane Djouadi - Dalel Aberkane.

This package includes the following algorithms:
1) A generalisation of the GLS periodogram: fit a Fourier series expansion with a fixed length (GLS when Fourier expansion length = 1).
2) A fit of a Fourier series with different lengths. For every trial frequency, we stop at the highest significant order (compare orders using F-Tests).
   The statistics is not an F-variable like in (1) but the ratio of the power divided by the variance of data (which are dependant variables).
3) A fit of a Fourier series with different lengths. For every trial frequency, we stop at the lowest significant order (compare orders using F-Tests)
    The statistics is not an F-variable like in (1) but the ratio of the power divided by the variance of data (non independant variables).
4) The Semi Keplerian peridogram : Damerdji et al. 2026 (https://arxiv.org/pdf/2612.07386)
4) Analysis of Variance          : Schwarzenberg-Czerny 1989MNRAS.241..153S
5) Conditional Entropy           : Graham et al. 2013MNRAS.434.3423G
6) String length                 : Stetson 1996PASP..108..851S (the weighting is slightly different than in Stetson's original paper)

There are 3 functionalities for each algorithm:
1) Compute the peridogram on a regular grid of frequencies.
2) Compute the Falsa Alarm distribution function using white noise realisations on the time sampling of the observations.
3) Compute the Falsa Alarm distribution function by shuffling the observations. For a set of N observations, we apply N-1 global rotations of 
   the observations: i^th observation becomes (i+1)^th observation, then (i+2)^th observation, ....

This package supports both mono-thread and multi-threads processing.
The Jar file has been compiled with Java OpenJDK-11. You can choose an other version by adapting the compilation script "PeriodFinderJava/makeJar.sh".

The repository includes two demonstations (Demo directory) in Jupyter(python), MATLAB et GNU Octave:
1) A comparison between the peridograms applied to the TESS light curve of a detached eclipsing binary star.
2) A comparison between the least squares peridograms applied to the Gaia radial velocity curve of Gaia BH2.
The demonstations have been tested with python-3.14, MATLAB 2023b and GNU Octave 11.1.0
