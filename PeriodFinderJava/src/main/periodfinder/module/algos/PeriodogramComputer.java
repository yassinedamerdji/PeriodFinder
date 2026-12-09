package periodfinder.module.algos;

import java.util.Arrays;

/**
 * This is the parent class of multi-thread periodogram computers.
 *
 * @author Y. Damerdji
 */
abstract class PeriodogramComputer extends Thread {

    /** The bad peridogram value. */
    protected static final double BAD_PERIDOGRAM_VALUE = 0.;

    /** The observation dates. */
    protected final double[] observationDates;

    /** The array of observations. */
    protected double[] theObservations;

    /** The number of observations. */
    protected final int numberOfObservations;

    /** The mean and the variance of observations . */
    protected double theObservationsStatistics;

    /** The number of trial frequencies. */
    protected final int numberOfTrialFrequencies;

    /** The number of frequencies before (case of multi-threads). */
    protected final int numberOfShiftFrequencies;

    /** A boolean to activate the periodogram computation. */
    private boolean computePeridogram;

    /** A boolean to activate the ECDF computation. */
    private boolean computeECDF;

    /** The output peridogram. */
    protected double[] periodogram;

    /** The number of Monte-Carlo realizations in the ECDF. */
    protected int numberOfMonteCarloRealizations;

    /** The gaussian random numbers. */
    protected double[][] gaussianRandomNumbers;

    /** The mean and variance of rows of the gaussian random numbers matrix. */
    protected double[] randomNumbersStatistics;

    /** The output ECDF. */
    protected double[] theECDF;

    /** The lowest frequency in the grid of trial frequencies. */
    protected final double lowestFrequency;

    /** The step frequency in the grid of trial frequencies. */
    protected final double stepFrequency;

    /**
     * Class constructor.
     *
     * @param inputNumberOfObservations     : the number of observations.
     * @param inputNumberOfTrialFrequencies : the number of trial frequencies.
     */
    protected PeriodogramComputer(final double[] inputObservationDates, final double inputLowestFrequency,
            final double inputStepFrequency, final int inputNumberOfShiftFrequencies,
            final int inputNumberOfTrialFrequencies) {

        observationDates = inputObservationDates;
        numberOfObservations = observationDates.length;
        lowestFrequency = inputLowestFrequency;
        stepFrequency = inputStepFrequency;
        numberOfShiftFrequencies = inputNumberOfShiftFrequencies;
        numberOfTrialFrequencies = inputNumberOfTrialFrequencies;

        computePeridogram = false;
        computeECDF = false;
    }

    /**
     * Compute the ECDF in a mono-thread process.
     *
     * @param inputGaussianRandomNumbers            : The gaussian random numbers.
     * @param inputVarianceOfGaussianRandomNumbers: The mean and variance of rows of
     *                                              the gaussian random numbers
     *                                              matrix.
     */
    protected void computeECDFMonoThread(final double[][] inputGaussianRandomNumbers,
            final double[] inputObservationStatistics) {

        gaussianRandomNumbers = inputGaussianRandomNumbers;
        numberOfMonteCarloRealizations = gaussianRandomNumbers.length;
        randomNumbersStatistics = inputObservationStatistics;
        theECDF = new double[numberOfMonteCarloRealizations];
        loopFrequenciesECDF();
        Arrays.sort(theECDF);
    }

    /**
     * Compute the ECDF in a multi-thread process.
     *
     * @param inputGaussianRandomNumbers            : The gaussian random numbers.
     * @param inputVarianceOfGaussianRandomNumbers: The mean and variance of rows of
     *                                              the gaussian random numbers
     *                                              matrix.
     */
    protected void computeECDFMultiThreads(final double[][] inputGaussianRandomNumbers,
            final double[] inputObservationStatistics) {

        gaussianRandomNumbers = inputGaussianRandomNumbers;
        numberOfMonteCarloRealizations = gaussianRandomNumbers.length;
        randomNumbersStatistics = inputObservationStatistics;
        theECDF = new double[numberOfMonteCarloRealizations];
        computePeridogram = false;
        computeECDF = true;
        start();
    }

    /**
     * Compute the periodogram in a mono-thread process.
     *
     * @param inputObservations    : the input observations.
     * @param inputMeanAndVariance : the mean and variance of the input
     *                             observations.
     */
    protected void computePeriodogramMonoThread(final double[] inputObservations,
            final double inputObservationsStatistics) {

        theObservations = inputObservations;
        theObservationsStatistics = inputObservationsStatistics;
        periodogram = new double[numberOfTrialFrequencies];
        loopFrequenciesPeridogram();
    }

    /**
     * Compute the periodogram in a multi-thread process.
     *
     * @param inputObservations    : the input observations.
     * @param inputMeanAndVariance : the mean and variance of the input
     *                             observations.
     */
    protected void computePeriodogramMultiThreads(final double[] inputObservations,
            final double inputObservationsStatistics) {

        theObservations = inputObservations;
        theObservationsStatistics = inputObservationsStatistics;
        periodogram = new double[numberOfTrialFrequencies];
        computePeridogram = true;
        computeECDF = false;
        start();
    }

    /**
     * Compute the periodogram value.
     *
     * @return the periodogram value.
     */
    protected abstract double computePeriodogramValue(final double[] meanSubtractedObservations,
            final double observationStatistics);

    /**
     * Get the periodogram array.
     *
     * @return the periodogram array.
     */
    public double[] getPeriodogram() {
        return periodogram;
    }

    /**
     * Get the ECDF array.
     *
     * @return the ECDF array.
     */
    public double[] getTheECDF() {
        return theECDF;
    }

    /**
     * Loop over frequencies to compute the ECDF.
     */
    protected abstract void loopFrequenciesECDF();

    /**
     * Loop over frequencies to compute the periodogram.
     */
    protected abstract void loopFrequenciesPeridogram();

    /**
     * Make the Monte-Carlo for a giver frequency.
     */
    protected abstract void makeMonteCarlo();

    /**
     * The thread run method.
     */
    @Override
    public void run() {

        if (computeECDF) {

            loopFrequenciesECDF();

            /* Sort ECDF after the merging procedure */

        } else if (computePeridogram) {

            loopFrequenciesPeridogram();
        }
    }
}
