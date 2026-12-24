package periodfinder.module.algos;

import java.util.Arrays;

import org.apache.commons.rng.UniformRandomProvider;
import org.apache.commons.rng.sampling.distribution.BoxMullerNormalizedGaussianSampler;
import org.apache.commons.rng.simple.RandomSource;

import periodfinder.module.containers.FrequencyGrid;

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
     * @param inputDates           : The observation dates.
     * @param inputErrorBars       : The observation error bars.
     * @param inputNumberOfThreads : The number of threads.
     * @param normalizeWeights     : True if we have to normalize weights, false
     *                             otherwise
     */
    public PeriodogramLauncher(final FrequencyGrid theFrequencyGrid, final double[] inputDates,
            final double[] inputErrorBars, final int inputNumberOfThreads, final boolean normalizeWeights) {

        if (inputNumberOfThreads <= 0) {
            System.out.println("Number of threads not valid, process with 1 thread");
            numberOfThreads = 1;
        } else {
            numberOfThreads = inputNumberOfThreads;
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
     * @param inputDates           : The observation dates.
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

        /* Finally we sort in ascending order the mergedECDF */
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

        /* Finally we sort in ascending order the mergedECDF */
        Arrays.sort(mergedECDF);

        return mergedECDF;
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

        for (final double weight : weights) {
            theSum += weight;
        }

        for (int index = 0; index < weights.length; index++) {
            weights[index] /= theSum;
        }
    }

    /**
     * Compute the periodogram.
     *
     * @param inputObservations : the observations.
     *
     * @return totalPeridogram : the peridogram.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    public double[] computePeriodogram(final double[] inputObservations) throws InterruptedException {

        if (inputObservations.length != observationDates.length) {
            System.out.println("The observations have not the same length as the dates");
            return null;
        }
        // pre-process the observations
        final double[] preprocessedObservations = preprocessObservations(inputObservations);

        if (numberOfThreads == 1) {

            thePeriodogramComputer[0].computePeriodogramMonoThread(preprocessedObservations);

            return thePeriodogramComputer[0].getPeriodogram();

        } else {

            /* Allocate the threads */
            allocateThreads();

            for (int iThread = 0; iThread < numberOfThreads; iThread++) {
                thePeriodogramComputer[iThread].computePeriodogramMultiThreads(preprocessedObservations);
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
     * Compute the ECDF by shuffling the observations, with 1 or multi-threads.
     *
     * @param numberOfMonteCarloRealisations : the number of Monte-Carlo
     *                                       realizations.
     *
     * @return the ECDF.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    public double[] computeShuffleECDF(final double[] inputObservations) throws InterruptedException {

        if (inputObservations.length != observationDates.length) {
            System.out.println("The observations have not the same length as the dates");
            return null;
        }

        return computeShuffleECDF(inputObservations, inputObservations.length - 1);
    }

    /**
     * Compute the ECDF by shuffling the observations, with 1 or multi-threads.
     *
     * @param numberOfMonteCarloRealisations : the number of Monte-Carlo
     *                                       realizations.
     * @param numberOfShuffles               : the number of applied shuffles
     *
     * @return the ECDF.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    public double[] computeShuffleECDF(final double[] inputObservations, final int numberOfShuffles)
            throws InterruptedException {

        int effectiveNumberOfShuffles = numberOfShuffles;

        if (numberOfShuffles <= 0) {
            return null;
        } else if (numberOfShuffles >= inputObservations.length) {
            effectiveNumberOfShuffles = inputObservations.length - 1;
        }

        // pre-process the observations
        final double[] preprocessedObservations = preprocessObservations(inputObservations);

        if (numberOfThreads == 1) {

            thePeriodogramComputer[0].computeShuffleCDFMonoThread(preprocessedObservations, effectiveNumberOfShuffles);

            return thePeriodogramComputer[0].getTheECDF();

        } else {

            /* Allocate the threads */
            allocateThreads();

            for (int iThread = 0; iThread < numberOfThreads; iThread++) {
                thePeriodogramComputer[iThread].computeShuffleCDFMultiThreads(preprocessedObservations,
                        effectiveNumberOfShuffles);
            }

            return combineECDFs(effectiveNumberOfShuffles);
        }
    }

    /**
     * Compute the ECDF with 1 or multi-threads.
     *
     * @param randomGaussianNumbers : The random gaussian numbers.
     *
     * @return the ECDF.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    private double[] computeWhiteNoiseECDF(final double[][] randomGaussianNumbers) throws InterruptedException {

        // We preprocess the gaussian numbers
        preprocessRandomNumbers(randomGaussianNumbers);

        if (numberOfThreads == 1) {

            thePeriodogramComputer[0].computeWhiteNoiseECDFMonoThread(randomGaussianNumbers);

            return thePeriodogramComputer[0].getTheECDF();

        } else {

            /* Allocate the threads */
            allocateThreads();

            for (int iThread = 0; iThread < numberOfThreads; iThread++) {

                thePeriodogramComputer[iThread].computeWhiteNoiseECDFMultiThreads(randomGaussianNumbers);
            }

            return combineECDFs(randomGaussianNumbers.length);
        }
    }

    /**
     * Compute the ECDF using white Gaussian noise realisations, with 1 or
     * multi-threads.
     *
     * @param numberOfMonteCarloRealisations : the number of Monte-Carlo
     *                                       realizations.
     * @param randomSeed                     : seed of the random number generator.
     *
     * @return the ECDF.
     *
     * @throws InterruptedException : Interruption of a thread.
     */
    public double[] computeWhiteNoiseECDF(final int numberOfMonteCarloRealisations, final long randomSeed)
            throws InterruptedException {

        final double[][] randomGaussianNumbers = new double[numberOfMonteCarloRealisations][observationDates.length];

        final UniformRandomProvider theUniformGenerator = RandomSource.MWC_256.create(randomSeed);
        final BoxMullerNormalizedGaussianSampler theRandomGenerator = new BoxMullerNormalizedGaussianSampler(
                theUniformGenerator);

        for (int iMC = 0; iMC < numberOfMonteCarloRealisations; iMC++) {

            if (isUnitWeight) {

                for (int iMes = 0; iMes < observationDates.length; iMes++) {

                    randomGaussianNumbers[iMC][iMes] = theRandomGenerator.sample();
                }

            } else {

                for (int iMes = 0; iMes < observationDates.length; iMes++) {

                    randomGaussianNumbers[iMC][iMes] = errorBars[iMes] * theRandomGenerator.sample();
                }
            }
        }

        return computeWhiteNoiseECDF(randomGaussianNumbers);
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

        if (totalNumberOfFrequencies <= numberOfThreads) {

            numberOfThreadsOneFrequencyMore = 0;
            numberOfTrialFrequenciesPerThreadPlusOne = 0;
            numberOfTrialFrequenciesPerThread = 1;
            numberOfThreads = totalNumberOfFrequencies;

        } else {

            // The quotient
            numberOfTrialFrequenciesPerThread = totalNumberOfFrequencies / numberOfThreads;
            // The rest : will be zero if 1 thread
            numberOfThreadsOneFrequencyMore = totalNumberOfFrequencies
                    - numberOfThreads * numberOfTrialFrequenciesPerThread;

            numberOfTrialFrequenciesPerThreadPlusOne = numberOfTrialFrequenciesPerThread + 1;
        }
    }

    /**
     * Compute the normalized weights
     *
     * @param inputErrorBars : the error bars
     *
     * @return the normalized weights
     */
    private double[] makeWeights(final double[] inputErrorBars) {

        final double[] theWeights = new double[inputErrorBars.length];

        for (int index = 0; index < inputErrorBars.length; index++) {
            theWeights[index] = 1. / (inputErrorBars[index] * inputErrorBars[index]);
        }

        return theWeights;
    }

    /**
     * Do the needed pre-processing to the observations
     *
     * @param inputObservations : the input observations.
     *
     * @return The pre-processed observations.
     */
    protected abstract double[] preprocessObservations(final double[] inputObservations);

    /**
     * Do the needed pre-processing to the random numbers before the Monte-Carlo
     *
     * @param randomGaussianNumbers : the gaussian random numbers
     */
    protected abstract void preprocessRandomNumbers(final double[][] randomGaussianNumbers);
}
