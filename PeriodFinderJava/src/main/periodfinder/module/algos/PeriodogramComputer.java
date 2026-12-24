package periodfinder.module.algos;

import java.util.Arrays;

/**
 * This is the parent class of multi-thread periodogram computers.
 *
 * @author Y. Damerdji
 */
abstract class PeriodogramComputer extends Thread {

    /** The computing mode */
    private static enum COMPUTING_MODE {

        /** Constructor state */
        CONSTRUCTOR_STATE,

        /** Compute the peridogram */
        PERIDOGRAM,

        /** Compute the CDF with gaussian white noise */
        CDF_WHITE_NOISE,

        /** Compute by shuffling the data */
        CDF_SHUFFLES
    };

    /** The running mode */
    private COMPUTING_MODE runningMode;

    /** The observation dates. */
    protected final double[] observationDates;

    /** The array of observations. */
    protected double[] theObservations;

    /** The number of observations. */
    protected final int numberOfObservations;

    /** numberOfObservations / 2 */
    protected final int halhNumberOfObservations;

    /** The number of trial frequencies. */
    protected final int numberOfTrialFrequencies;

    /** The number of frequencies before (case of multi-threads). */
    protected final int numberOfShiftFrequencies;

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
        halhNumberOfObservations = numberOfObservations / 2;
        lowestFrequency = inputLowestFrequency;
        stepFrequency = inputStepFrequency;
        numberOfShiftFrequencies = inputNumberOfShiftFrequencies;
        numberOfTrialFrequencies = inputNumberOfTrialFrequencies;

        runningMode = COMPUTING_MODE.CONSTRUCTOR_STATE;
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
        runningMode = COMPUTING_MODE.PERIDOGRAM;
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
        runningMode = COMPUTING_MODE.PERIDOGRAM;
        start();
    }

    /**
     * Compute the periodogram in a mono-thread process.
     *
     * @param inputObservations : the input observations.
     * @param numberOfShuffles  : the number of applied shuffles
     */
    protected void computeShuffleCDFMonoThread(final double[] inputObservations, final int numberOfShuffles) {

        theObservations = inputObservations;
        fillObservationStatistics();
        numberOfMonteCarloRealizations = numberOfShuffles;
        theECDF = new double[numberOfMonteCarloRealizations];
        runningMode = COMPUTING_MODE.CDF_SHUFFLES;
        loopFrequenciesShuffleECDF();
        Arrays.sort(theECDF);
    }

    /**
     * Compute the periodogram in a multi-thread process.
     *
     * @param inputObservations : the input observations.
     * @param numberOfShuffles  : the number of applied shuffles
     */
    protected void computeShuffleCDFMultiThreads(final double[] inputObservations, final int numberOfShuffles) {

        /* Must create a copy here because we will shuffle the array */
        theObservations = inputObservations.clone();
        fillObservationStatistics();
        numberOfMonteCarloRealizations = numberOfShuffles;
        theECDF = new double[numberOfMonteCarloRealizations];
        runningMode = COMPUTING_MODE.CDF_SHUFFLES;
        start();
    }

    /**
     * Compute the ECDF common part of preparations.
     *
     * @param inputGaussianRandomNumbers : The gaussian random numbers.
     */
    private void computeWhiteNoiseECDF(final double[][] inputGaussianRandomNumbers) {

        gaussianRandomNumbers = inputGaussianRandomNumbers;
        numberOfMonteCarloRealizations = gaussianRandomNumbers.length;
        fillRandomNumbersStatistics();
        theECDF = new double[numberOfMonteCarloRealizations];
        runningMode = COMPUTING_MODE.CDF_WHITE_NOISE;
    }

    /**
     * Compute the ECDF in a mono-thread process.
     *
     * @param inputGaussianRandomNumbers : The gaussian random numbers.
     */
    protected void computeWhiteNoiseECDFMonoThread(final double[][] inputGaussianRandomNumbers) {

        computeWhiteNoiseECDF(inputGaussianRandomNumbers);
        loopFrequenciesWhiteNoiseECDF();
        Arrays.sort(theECDF);
    }

    /**
     * Compute the ECDF in a multi-thread process.
     *
     * @param inputGaussianRandomNumbers : The gaussian random numbers.
     */
    protected void computeWhiteNoiseECDFMultiThreads(final double[][] inputGaussianRandomNumbers) {

        computeWhiteNoiseECDF(inputGaussianRandomNumbers);
        start();
    }

    /**
     * Shuffle the observations
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     * @param indexShift         : The index of shift when we shuffle (rotate)the
     *                           observations
     */
    protected abstract void doObservationShuffle(final double[][] copyOfObservations, final int indexShift);

    /**
     * Shuffle the observations
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     * @param indexShift         : The index of shift when we shuffle (rotate)the
     *                           observations
     */
    protected final void doObservationShuffleUnitWeight(final double[][] copyOfObservations, final int indexShift) {

        final int numberOfCopied = numberOfObservations - indexShift;

        System.arraycopy(copyOfObservations[0], indexShift, theObservations, 0, numberOfCopied);
        System.arraycopy(copyOfObservations[0], 0, theObservations, numberOfCopied, indexShift);

        /* Swap the first and the middle */
        final double theValue = theObservations[0];
        theObservations[0] = theObservations[halhNumberOfObservations];
        theObservations[halhNumberOfObservations] = theValue;
    }

    /**
     * Shuffle the observations
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     * @param weights            : the weights.
     * @param indexShift         : The index of shift when we shuffle (rotate)the
     *                           observations
     */
    protected final void doObservationShuffleWeighted(final double[][] copyOfObservations, final double[] weights,
            final int indexShift) {

        final int numberOfCopied = numberOfObservations - indexShift;

        System.arraycopy(copyOfObservations[0], indexShift, theObservations, 0, numberOfCopied);
        System.arraycopy(copyOfObservations[0], 0, theObservations, numberOfCopied, indexShift);
        System.arraycopy(copyOfObservations[1], indexShift, weights, 0, numberOfCopied);
        System.arraycopy(copyOfObservations[1], 0, weights, numberOfCopied, indexShift);

        /* Swap the first and the middle */
        final double theValue = theObservations[0];
        theObservations[0] = theObservations[halhNumberOfObservations];
        theObservations[halhNumberOfObservations] = theValue;

        final double theWeight = weights[0];
        weights[0] = weights[halhNumberOfObservations];
        weights[halhNumberOfObservations] = theWeight;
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
     * Loop over frequencies to compute the periodogram.
     */
    protected abstract void loopFrequenciesPeridogram();

    /**
     * Loop over frequencies to compute shuffling data ECDF.
     */
    protected abstract void loopFrequenciesShuffleECDF();

    /**
     * Loop over frequencies to compute the ECDF.
     */
    protected abstract void loopFrequenciesWhiteNoiseECDF();

    /**
     * Make a copy for observations for shuffle
     *
     * @return a copy of the observations (and the weights if the computation is
     *         weighted).
     */
    protected abstract double[][] makeCopyOfObservationsForShuffle();

    /**
     * Make a copy for observations for shuffle
     *
     * @return a copy of the observations (and the weights if the computation is
     *         weighted).
     */
    protected final double[][] makeCopyOfObservationsForShuffleUnitWeight() {

        /* Create a copy of the observation */
        final double[][] copyOfObservations = new double[1][numberOfObservations];
        System.arraycopy(theObservations, 0, copyOfObservations[0], 0, numberOfObservations);

        return copyOfObservations;
    }

    /**
     * Make a copy for observations for shuffle
     *
     * @param weights : the weights
     *
     * @return a copy of the observations (and the weights if the computation is
     *         weighted).
     */
    protected final double[][] makeCopyOfObservationsForShuffleWeighted(final double[] weights) {

        /* Create a copy of the observation */
        final double[][] copyOfObservations = new double[2][numberOfObservations];
        System.arraycopy(theObservations, 0, copyOfObservations[0], 0, numberOfObservations);
        System.arraycopy(weights, 0, copyOfObservations[1], 0, numberOfObservations);

        return copyOfObservations;
    }

    /**
     * Make the Monte-Carlo for a giver frequency.
     */
    protected abstract void makeMonteCarlo();

    /**
     * Reset the observations for shuffle
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     */
    protected abstract void resetObservationsForShuffle(final double[][] copyOfObservations);

    /**
     * Reset the observations for shuffle
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     */
    protected final void resetObservationsForShuffleUnitWeight(final double[][] copyOfObservations) {
        System.arraycopy(copyOfObservations[0], 0, theObservations, 0, numberOfObservations);
    }

    /**
     * Reset the observations for shuffle
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     *
     * @param weights            : the weights.
     */
    protected final void resetObservationsForShuffleWeighted(final double[][] copyOfObservations,
            final double[] weights) {
        System.arraycopy(copyOfObservations[0], 0, theObservations, 0, numberOfObservations);
        System.arraycopy(copyOfObservations[1], 0, weights, 0, numberOfObservations);
    }

    /**
     * The thread run method.
     */
    @Override
    public void run() {

        switch (runningMode) {
        case PERIDOGRAM:
            loopFrequenciesPeridogram();
            break;
        case CDF_WHITE_NOISE:
            loopFrequenciesWhiteNoiseECDF();
            break;
        default:
            loopFrequenciesShuffleECDF();
            break;
        }
    }
}
