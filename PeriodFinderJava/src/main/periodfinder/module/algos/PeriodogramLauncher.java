package periodfinder.module.algos;

import java.util.Arrays;

import org.apache.commons.rng.UniformRandomProvider;
import org.apache.commons.rng.sampling.distribution.BoxMullerNormalizedGaussianSampler;
import org.apache.commons.rng.simple.RandomSource;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.containers.ObservationStatistics;

/**
 * This is the entry point to select and launch the periodogram of ECDF
 * computation.
 *
 * @author Y. Damerdji
 */
public abstract class PeriodogramLauncher {

    /** The default number of threads */
    static final int DEFAULT_NUMBER_OF_THREADS = 1;

    /** The periodogram constants */
    protected final PeriodogramComputer[] thePeriodogramComputer;

    /** The observation dates. */
    protected final double[] observationDates;

    /** The observation error bars. */
    protected double[] errorBars;

    /** The observation normalized weights. */
    protected double[] weights;

    /** The number of threads. */
    protected int numberOfThreads;

    /** The number of threads. */
    protected int numberOfThreadsOneFrequencyMore;

    /** The number of trial frequencies per thread. */
    protected int numberOfTrialFrequenciesPerThread;

    /** The number of trial frequencies per thread plus one */
    protected int numberOfTrialFrequenciesPerThreadPlusOne;

    /** The number of trial frequencies o be processed. */
    private final int totalNumberOfTrialFrequencies;

    /** The lowest frequency */
    protected final double lowestFrequency;

    /** The frequency step */
    protected final double stepFrequency;

    protected final boolean isUnitWeight;

    /**
     * The class constructor.
     *
     * @param theFrequencyGrid     : The grid of trial frequencies.
     * @param inputErrorBars       : The observation error bars.
     * @param inputNumberOfThreads : The number of threads.
     */
    public PeriodogramLauncher(final FrequencyGrid theFrequencyGrid, final double[] inputDates,
            final double[] inputErrorBars, final int inputNumberOfThreads, final boolean normalizeWeights) {

        if (inputNumberOfThreads <= 0) {
            System.out.println("Number of threads not valid, process with 1 thread");
            numberOfThreads = 1;
        } else {
            numberOfThreads = inputNumberOfThreads;
            // System.out.println("Process with " + numberOfThreads + " threads");
        }

        observationDates = inputDates;

        isUnitWeight = false;
        errorBars = inputErrorBars;
        weights = makeWeights(errorBars);

        if (normalizeWeights) {
            computeNormalizedWeights();
        }

        thePeriodogramComputer = new PeriodogramComputer[numberOfThreads];
        totalNumberOfTrialFrequencies = theFrequencyGrid.getNumberOfTrialFrequencies();
        fillArrayOfFrequencies(theFrequencyGrid);

        lowestFrequency = theFrequencyGrid.getLowestFrequency();
        stepFrequency = theFrequencyGrid.getStepOfFrequency();
    }

    /**
     * The class constructor.
     *
     * @param theFrequencyGrid     : The grid of trial frequencies.
     * @param inputErrorBars       : The observation error bars.
     * @param inputNumberOfThreads : The number of threads.
     */
    public PeriodogramLauncher(final FrequencyGrid theFrequencyGrid, final double[] inputDates,
            final int inputNumberOfThreads) {

        if (inputNumberOfThreads <= 0) {
            System.out.println("Number of threads not valid, process with 1 thread");
            numberOfThreads = 1;
        } else {
            numberOfThreads = inputNumberOfThreads;
            // System.out.println("Process with " + numberOfThreads + " threads");
        }

        observationDates = inputDates;

        isUnitWeight = true;

        thePeriodogramComputer = new PeriodogramComputer[numberOfThreads];
        totalNumberOfTrialFrequencies = theFrequencyGrid.getNumberOfTrialFrequencies();
        fillArrayOfFrequencies(theFrequencyGrid);

        lowestFrequency = theFrequencyGrid.getLowestFrequency();
        stepFrequency = theFrequencyGrid.getStepOfFrequency();
    }

    /** Allocate the threads */
    protected abstract void allocateThreads();

    /**
     * Combine the ECDFs from threads.
     *
     * @param numberOfMonteCarloRealisations : the number of Monte-Carlo
     *                                       realizations.
     *
     * @return mergedECDF : The merged ECDF.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    protected abstract double[] combineECDFs(final int numberOfMonteCarloRealisations) throws InterruptedException;

    /**
     * Combine the ECDFs from threads when we have to maximize the ECDF.
     *
     * @param numberOfMonteCarloRealisations : the number of Monte-Carlo
     *                                       realizations.
     *
     * @return mergedECDF : The merged ECDF.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    protected double[] combineECDFsMaximum(final int numberOfMonteCarloRealisations) throws InterruptedException {

        final double[] mergedECDF = new double[numberOfMonteCarloRealisations];

        for (int iThread = 0; iThread < numberOfThreads; iThread++) {

            thePeriodogramComputer[iThread].join();
            thePeriodogramComputer[iThread].interrupt();
            final double[] oneThreadCDF = thePeriodogramComputer[iThread].getTheECDF();

            for (int iMC = 0; iMC < mergedECDF.length; iMC++) {

                if (mergedECDF[iMC] < oneThreadCDF[iMC]) {
                    mergedECDF[iMC] = oneThreadCDF[iMC];
                }
            }
        }

        /* Finally we sort the mcHighestPeakValue to get the CDF */
        Arrays.sort(mergedECDF);

        return mergedECDF;
    }

    /**
     * Combine the ECDFs from threads when we have to minimize the ECDF.
     *
     * @param numberOfMonteCarloRealisations : the number of Monte-Carlo
     *                                       realizations.
     *
     * @return mergedECDF : The merged ECDF.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    protected double[] combineECDFsMinimum(final int numberOfMonteCarloRealisations) throws InterruptedException {

        final double[] mergedECDF = new double[numberOfMonteCarloRealisations];
        Arrays.fill(mergedECDF, Double.POSITIVE_INFINITY);

        for (int iThread = 0; iThread < numberOfThreads; iThread++) {

            thePeriodogramComputer[iThread].join();
            thePeriodogramComputer[iThread].interrupt();
            final double[] oneThreadCDF = thePeriodogramComputer[iThread].getTheECDF();

            for (int iMC = 0; iMC < mergedECDF.length; iMC++) {

                if (mergedECDF[iMC] > oneThreadCDF[iMC]) {
                    mergedECDF[iMC] = oneThreadCDF[iMC];
                }
            }
        }

        /* Finally we sort the mcHighestPeakValue to get the CDF */
        Arrays.sort(mergedECDF);

        return mergedECDF;
    }

    /**
     * Compute the ECDF with 1 or multi-threads.
     *
     * @param randomGaussianNumbers  : The random gaussian numbers.
     * @param randomNumberStatistics : The means and variances of rows of the random
     *                               gaussian numbers matrix.
     *
     * @return the ECDF.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    public double[] computeECDF(final double[][] randomGaussianNumbers, final double[] randomNumberStatistics)
            throws InterruptedException {

        if (numberOfThreads == 1) {

            thePeriodogramComputer[0].computeECDFMonoThread(randomGaussianNumbers, randomNumberStatistics);

            return thePeriodogramComputer[0].getTheECDF();

        } else {

            /* Allocate the threads */
            allocateThreads();

            for (int iThread = 0; iThread < numberOfThreads; iThread++) {

                thePeriodogramComputer[iThread].computeECDFMultiThreads(randomGaussianNumbers, randomNumberStatistics);
            }

            return combineECDFs(randomNumberStatistics.length);
        }
    }

    /**
     * Compute the ECDF with 1 or multi-threads.
     *
     * @param numberOfMonteCarloRealisations : the number of Monte-Carlo
     *                                       realizations.
     * @param randomSeed                     : seed of the random number generator.
     *
     * @return the ECDF.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    public double[] computeECDF(final int numberOfMonteCarloRealisations, final long randomSeed)
            throws InterruptedException {

        final double[][] randomGaussianNumbers = new double[numberOfMonteCarloRealisations][observationDates.length];
        final double[] randomNumberStatistics = new double[numberOfMonteCarloRealisations];

        final UniformRandomProvider theUniformGenerator = RandomSource.MWC_256.create(randomSeed);
        final BoxMullerNormalizedGaussianSampler theRandomGenerator = new BoxMullerNormalizedGaussianSampler(
                theUniformGenerator);

        for (int iMC = 0; iMC < numberOfMonteCarloRealisations; iMC++) {

            if (isUnitWeight) {

                for (int iMes = 0; iMes < observationDates.length; iMes++) {

                    randomGaussianNumbers[iMC][iMes] = theRandomGenerator.sample();
                }

                preprocessObservationInlineUnitWeights(randomGaussianNumbers[iMC]);

            } else {

                for (int iMes = 0; iMes < observationDates.length; iMes++) {

                    randomGaussianNumbers[iMC][iMes] = errorBars[iMes] * theRandomGenerator.sample();
                }

                preprocessObservationInlineWeighted(randomGaussianNumbers[iMC]);
            }

            randomNumberStatistics[iMC] = fillStatistics(randomGaussianNumbers[iMC]);
        }

        return computeECDF(randomGaussianNumbers, randomNumberStatistics);
    }

    /**
     * Compute the normalized weights
     *
     * @param theErrors : the error bars
     *
     * @return the normalized weights
     */
    private void computeNormalizedWeights() {

        double theSum = 0.;

        for (int index = 0; index < weights.length; index++) {
            theSum += weights[index];
        }

        for (int index = 0; index < weights.length; index++) {
            weights[index] /= theSum;
        }
    }

    /**
     * Compute the periodogram.
     *
     * @param observations : the observations.
     *
     * @return totalPeridogram : the peridogram.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    public double[] computePeriodogram(final double[] observations) throws InterruptedException {

        // Subtract the mean of observations
        final double[] meanSubtractedObservations;
        if (isUnitWeight) {
            meanSubtractedObservations = preprocessObservationUnitWeights(observations);
        } else {
            meanSubtractedObservations = preprocessObservationWeighted(observations);
        }

        final double theObservationStatistics = fillStatistics(meanSubtractedObservations);

        if (numberOfThreads == 1) {

            thePeriodogramComputer[0].computePeriodogramMonoThread(meanSubtractedObservations,
                    theObservationStatistics);

            return thePeriodogramComputer[0].getPeriodogram();

        } else {

            /* Allocate the threads */
            allocateThreads();

            for (int iThread = 0; iThread < numberOfThreads; iThread++) {
                thePeriodogramComputer[iThread].computePeriodogramMultiThreads(meanSubtractedObservations,
                        theObservationStatistics);
            }

            final double[] totalPeridogram = new double[totalNumberOfTrialFrequencies];
            int indexStartFrequency = 0;

            for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {
                thePeriodogramComputer[iThread].join();
                thePeriodogramComputer[iThread].interrupt();
                System.arraycopy(thePeriodogramComputer[iThread].getPeriodogram(), 0, totalPeridogram,
                        indexStartFrequency, numberOfTrialFrequenciesPerThreadPlusOne);
                indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
            }

            for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {
                thePeriodogramComputer[iThread].join();
                thePeriodogramComputer[iThread].interrupt();
                System.arraycopy(thePeriodogramComputer[iThread].getPeriodogram(), 0, totalPeridogram,
                        indexStartFrequency, numberOfTrialFrequenciesPerThread);
                indexStartFrequency += numberOfTrialFrequenciesPerThread;
            }

            return totalPeridogram;
        }
    }

    /**
     * Compute the number of frequencies per thread.
     *
     * @param theFrequencyGrid : the input grid of frequencies.
     */
    private void fillArrayOfFrequencies(final FrequencyGrid theFrequencyGrid) {

        // We want to split m processes on n threads :
        // n1 threads will process c frequencies, while the (n - n1) remaining threads
        // will process (c + 1) frequencies
        // m = n1 c + (n - n1) (c + 1)
        // m = c n + (n - n1)
        // Which can be written as :
        // m = quotient n + rest
        // Then:
        // c = quotient
        // n - n1 = rest

        final int totalNumberOfFrequencies = theFrequencyGrid.getNumberOfTrialFrequencies();
        // The quotient
        numberOfTrialFrequenciesPerThread = totalNumberOfFrequencies / numberOfThreads;
        // The rest : will be zero if 1 thread
        numberOfThreadsOneFrequencyMore = totalNumberOfFrequencies
                - numberOfThreads * numberOfTrialFrequenciesPerThread;

        numberOfTrialFrequenciesPerThreadPlusOne = numberOfTrialFrequenciesPerThread + 1;

        // If the number of frequencies is smaller than the number of threads, we modify
        // the number of threads
        if (numberOfTrialFrequenciesPerThread == 0) {
            numberOfThreads = numberOfTrialFrequenciesPerThreadPlusOne;
        }
    }

    protected abstract double fillStatistics(final double[] meanSubtractedObservations);

    /**
     * Compute the normalized weights
     *
     * @param theErrors : the error bars
     *
     * @return the normalized weights
     */
    private double[] makeWeights(final double[] errorBars) {

        final double[] theWeights = new double[errorBars.length];

        for (int index = 0; index < errorBars.length; index++) {
            theWeights[index] = 1. / (errorBars[index] * errorBars[index]);
        }

        return theWeights;
    }

    protected void preprocessObservationInlineUnitWeights(final double[] observations) {
        ObservationStatistics.subtractMeanInLine(observations);
    }

    protected void preprocessObservationInlineWeighted(final double[] observations) {
        ObservationStatistics.subtractMeanInLine(weights, observations);
    }

    protected double[] preprocessObservationUnitWeights(final double[] observations) {
        return ObservationStatistics.subtractMean(observations);
    }

    protected double[] preprocessObservationWeighted(final double[] observations) {
        return ObservationStatistics.subtractMean(weights, observations);
    }
}
