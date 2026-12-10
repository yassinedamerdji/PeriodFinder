package periodfinder.module.algos;

import java.util.Arrays;

/**
 * This is the parent class of multi-thread periodogram computers.
 *
 * @author Y. Damerdji
 */
abstract class PeriodogramComputer extends Thread {

    /** The bad peridogram value. */
    protected static final double BAD_PERIDOGRAM_VALUE = Double.NaN;

    /** The observation dates. */
    protected final double[] observationDates;

    /** The array of observations. */
    protected double[] theObservations;

    /** The number of observations. */
    protected final int numberOfObservations;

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

    /** The output ECDF. */
    protected double[] theECDF;

    /** The lowest frequency in the grid of trial frequencies. */
    protected final double lowestFrequency;

    /** The step frequency in the grid of trial frequencies. */
    protected final double stepFrequency;

    /** The current frequency. */
    protected double currentFrequency;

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
     * Compute the ECDF common part of preparations.
     *
     * @param inputGaussianRandomNumbers : The gaussian random numbers.
     */
    private void computeECDF(final double[][] inputGaussianRandomNumbers) {

        gaussianRandomNumbers = inputGaussianRandomNumbers;
        numberOfMonteCarloRealizations = gaussianRandomNumbers.length;
        fillRandomNumbersStatistics();
        theECDF = new double[numberOfMonteCarloRealizations];
    }

    /**
     * Compute the ECDF in a mono-thread process.
     *
     * @param inputGaussianRandomNumbers : The gaussian random numbers.
     */
    protected void computeECDFMonoThread(final double[][] inputGaussianRandomNumbers) {

        computeECDF(inputGaussianRandomNumbers);
        loopFrequenciesECDF();
        Arrays.sort(theECDF);
    }

    /**
     * Compute the ECDF in a multi-thread process.
     *
     * @param inputGaussianRandomNumbers : The gaussian random numbers.
     */
    protected void computeECDFMultiThreads(final double[][] inputGaussianRandomNumbers) {

        computeECDF(inputGaussianRandomNumbers);
        computePeridogram = false;
        computeECDF = true;
        start();
    }

    /**
     * Compute the periodogram value of the noise realizations.
     *
     * @param indexOfRealization : The index of gaussian noise realization.
     *
     * @return the periodogram value of the noise realizations.
     */
    protected abstract double computeNoisePeriodogramValue(final int indexOfRealization);

    /**
     * Compute the periodogram value of the observations.
     *
     * @return the periodogram value of the observations.
     */
    protected abstract double computeObservationPeriodogramValue();

    /**
     * Compute the periodogram in a mono-thread process.
     *
     * @param inputObservations : the input observations.
     */
    protected void computePeriodogramMonoThread(final double[] inputObservations) {

        theObservations = inputObservations;
        fillObservationStatistics();
        periodogram = new double[numberOfTrialFrequencies];
        loopFrequenciesPeridogram();
    }

    /**
     * Compute the periodogram in a multi-thread process.
     *
     * @param inputObservations : the input observations.
     */
    protected void computePeriodogramMultiThreads(final double[] inputObservations) {

        theObservations = inputObservations;
        fillObservationStatistics();
        periodogram = new double[numberOfTrialFrequencies];
        computePeridogram = true;
        computeECDF = false;
        start();
    }

    /**
     * Fill the statistics related to the observations
     */
    protected abstract void fillObservationStatistics();

    /**
     * Fill the statistics related to the gaussian numbers
     */
    protected abstract void fillRandomNumbersStatistics();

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
