package periodfinder.module.algos;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.containers.ObservationStatistics;

/**
 * This is the entry point to select and launch the periodogram of ECDF
 * computation.
 *
 * Heck, A.; Manfroid, J.; Mersch, G., 1985, A&AS, 59, 63. Reinvented by
 * Zechmeister and Kurster 2009.
 *
 * @author Y. Damerdji
 */
public final class FourierSeriesPeridodogramLauncher extends PeriodogramLauncher {

    /** Default value for the number of frequencies with cos and sin optimization */
    static final int RESET_COSINE_SINE_EVERY_DEFAULT = 1;

    /** The length of the Fourier series */
    private final int fourierSeriesLength;

    /** The number of frequencies with cos and sin optimization */
    private final int resetCosinSineEvery;

    /** The type of the wanted Fourier series */
    private final FourierSeriesType theSeriesType;

    /**
     * The class constructor.
     *
     * @param theType                  : The type of Fourier series expansion.
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param inputFourierSeriesLength : The length of the Fourier series
     */
    public FourierSeriesPeridodogramLauncher(final FourierSeriesType theType, final int inputFourierSeriesLength,
            final FrequencyGrid inputFrequencyGrid, final double[] dates) {

        this(theType, inputFourierSeriesLength, inputFrequencyGrid, dates, RESET_COSINE_SINE_EVERY_DEFAULT,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param theType                  : The type of Fourier series expansion.
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param errorBars                : the observation error bars.
     * @param inputFourierSeriesLength : The length of the Fourier series
     */
    public FourierSeriesPeridodogramLauncher(final FourierSeriesType theType, final int inputFourierSeriesLength,
            final FrequencyGrid inputFrequencyGrid, final double[] dates, final double[] errorBars) {

        this(theType, inputFourierSeriesLength, inputFrequencyGrid, dates, errorBars, RESET_COSINE_SINE_EVERY_DEFAULT,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param theType                  : The type of Fourier series expansion.
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param errorBars                : the observation error bars.
     * @param inputFourierSeriesLength : The length of the Fourier series
     * @param inputResetCosinSineEvery : We use optimization formula to compute
     *                                 cos(phase) and sin(phase). This number
     *                                 indicates the number of loops with optimized
     *                                 sinus and cosinus.
     */
    public FourierSeriesPeridodogramLauncher(final FourierSeriesType theType, final int inputFourierSeriesLength,
            final FrequencyGrid inputFrequencyGrid, final double[] dates, final double[] errorBars,
            final int inputResetCosinSineEvery) {

        this(theType, inputFourierSeriesLength, inputFrequencyGrid, dates, errorBars, inputResetCosinSineEvery,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param theType                  : The type of Fourier series expansion.
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param inputErrorBars           : the observation error bars.
     * @param inputFourierSeriesLength : The length of the Fourier series
     * @param inputResetCosinSineEvery : We use optimization formula to compute
     *                                 cos(phase) and sin(phase). This number
     *                                 indicates the number of loops with optimized
     *                                 sinus and cosinus.
     * @param inputNumberOfThreads     : the number of threads.
     */
    public FourierSeriesPeridodogramLauncher(final FourierSeriesType theType, final int inputFourierSeriesLength,
            final FrequencyGrid inputFrequencyGrid, final double[] dates, final double[] inputErrorBars,
            final int inputResetCosinSineEvery, final int inputNumberOfThreads) {

        super(inputFrequencyGrid, dates, inputErrorBars, inputNumberOfThreads, true);

        theSeriesType = theType;
        resetCosinSineEvery = inputResetCosinSineEvery;
        fourierSeriesLength = inputFourierSeriesLength;

        if (numberOfThreads == 1) {
            /* No threads : build the object once */
            switch (theSeriesType) {

            case FIXED_LENGTH:
                thePeriodogramComputer[0] = new FixedFourierSeriesWeightedPeridodogramComputer(fourierSeriesLength,
                        dates, weights, lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread,
                        inputResetCosinSineEvery);
                break;

            case HIGHER_LENGTH:
                thePeriodogramComputer[0] = new HigherFourierSeriesWeightedPeridodogramComputer(fourierSeriesLength,
                        dates, weights, lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread,
                        inputResetCosinSineEvery);
                break;

            default:
                // Lower
                thePeriodogramComputer[0] = new LowerFourierSeriesWeightedPeridodogramComputer(fourierSeriesLength,
                        dates, weights, lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread,
                        inputResetCosinSineEvery);
                break;
            }
        }
    }

    /**
     * The class constructor
     *
     * @param theType                  : The type of Fourier series expansion.
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param errorBars                : the observation error bars.
     * @param inputFourierSeriesLength : The length of the Fourier series
     * @param inputResetCosinSineEvery : We use optimization formula to compute
     *                                 cos(phase) and sin(phase). This number
     *                                 indicates the number of loops with optimized
     *                                 sinus and cosinus.
     */
    public FourierSeriesPeridodogramLauncher(final FourierSeriesType theType, final int inputFourierSeriesLength,
            final FrequencyGrid inputFrequencyGrid, final double[] dates, final int inputResetCosinSineEvery) {

        this(theType, inputFourierSeriesLength, inputFrequencyGrid, dates, inputResetCosinSineEvery,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param theType                  : The type of Fourier series expansion.
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param inputErrorBars           : the observation error bars.
     * @param inputFourierSeriesLength : The length of the Fourier series
     * @param inputResetCosinSineEvery : We use optimization formula to compute
     *                                 cos(phase) and sin(phase). This number
     *                                 indicates the number of loops with optimized
     *                                 sinus and cosinus.
     * @param inputNumberOfThreads     : the number of threads.
     */
    public FourierSeriesPeridodogramLauncher(final FourierSeriesType theType, final int inputFourierSeriesLength,
            final FrequencyGrid inputFrequencyGrid, final double[] dates, final int inputResetCosinSineEvery,
            final int inputNumberOfThreads) {

        super(inputFrequencyGrid, dates, inputNumberOfThreads);

        theSeriesType = theType;
        resetCosinSineEvery = inputResetCosinSineEvery;
        fourierSeriesLength = inputFourierSeriesLength;

        if (numberOfThreads == 1) {
            /* No threads : build the object once */
            switch (theSeriesType) {

            case FIXED_LENGTH:
                thePeriodogramComputer[0] = new FixedFourierSeriesUnitWeightPeridodogramComputer(fourierSeriesLength,
                        dates, lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread,
                        inputResetCosinSineEvery);
                break;

            case HIGHER_LENGTH:
                thePeriodogramComputer[0] = new HigherFourierSeriesUnitWeightPeridodogramComputer(fourierSeriesLength,
                        dates, lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread,
                        inputResetCosinSineEvery);
                break;

            default:
                // Lower
                thePeriodogramComputer[0] = new LowerFourierSeriesUnitWeightPeridodogramComputer(fourierSeriesLength,
                        dates, lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread,
                        inputResetCosinSineEvery);
                break;
            }
        }
    }

    /** Allocate the threads */
    @Override
    protected void allocateThreads() {

        if (isUnitWeight) {
            allocateThreadsUnitWeight();
        } else {
            allocateThreadsWeighted();
        }
    }

    /** Allocate the threads */
    private void allocateThreadsUnitWeight() {

        int indexStartFrequency = 0;

        for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {

            switch (theSeriesType) {

            case FIXED_LENGTH:
                thePeriodogramComputer[iThread] = new FixedFourierSeriesUnitWeightPeridodogramComputer(
                        fourierSeriesLength, observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThreadPlusOne, resetCosinSineEvery);
                break;

            case HIGHER_LENGTH:
                thePeriodogramComputer[iThread] = new HigherFourierSeriesUnitWeightPeridodogramComputer(
                        fourierSeriesLength, observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThreadPlusOne, resetCosinSineEvery);
                break;

            default:
                // Lower
                thePeriodogramComputer[iThread] = new LowerFourierSeriesUnitWeightPeridodogramComputer(
                        fourierSeriesLength, observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThreadPlusOne, resetCosinSineEvery);
                break;
            }

            indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
        }

        for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {

            switch (theSeriesType) {

            case FIXED_LENGTH:
                thePeriodogramComputer[iThread] = new FixedFourierSeriesUnitWeightPeridodogramComputer(
                        fourierSeriesLength, observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThread, resetCosinSineEvery);
                break;

            case HIGHER_LENGTH:
                thePeriodogramComputer[iThread] = new HigherFourierSeriesUnitWeightPeridodogramComputer(
                        fourierSeriesLength, observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThread, resetCosinSineEvery);
                break;

            default:
                // Lower
                thePeriodogramComputer[iThread] = new LowerFourierSeriesUnitWeightPeridodogramComputer(
                        fourierSeriesLength, observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThread, resetCosinSineEvery);
                break;
            }

            indexStartFrequency += numberOfTrialFrequenciesPerThread;
        }
    }

    /** Allocate the threads. */
    private void allocateThreadsWeighted() {

        int indexStartFrequency = 0;

        for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {

            switch (theSeriesType) {

            case FIXED_LENGTH:
                thePeriodogramComputer[iThread] = new FixedFourierSeriesWeightedPeridodogramComputer(
                        fourierSeriesLength, observationDates, weights, lowestFrequency, stepFrequency,
                        indexStartFrequency, numberOfTrialFrequenciesPerThreadPlusOne, resetCosinSineEvery);
                break;

            case HIGHER_LENGTH:
                thePeriodogramComputer[iThread] = new HigherFourierSeriesWeightedPeridodogramComputer(
                        fourierSeriesLength, observationDates, weights, lowestFrequency, stepFrequency,
                        indexStartFrequency, numberOfTrialFrequenciesPerThreadPlusOne, resetCosinSineEvery);
                break;

            default:
                // Lower
                thePeriodogramComputer[iThread] = new LowerFourierSeriesWeightedPeridodogramComputer(
                        fourierSeriesLength, observationDates, weights, lowestFrequency, stepFrequency,
                        indexStartFrequency, numberOfTrialFrequenciesPerThreadPlusOne, resetCosinSineEvery);
                break;
            }

            indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
        }

        for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {

            switch (theSeriesType) {

            case FIXED_LENGTH:
                thePeriodogramComputer[iThread] = new FixedFourierSeriesWeightedPeridodogramComputer(
                        fourierSeriesLength, observationDates, weights, lowestFrequency, stepFrequency,
                        indexStartFrequency, numberOfTrialFrequenciesPerThread, resetCosinSineEvery);
                break;

            case HIGHER_LENGTH:
                thePeriodogramComputer[iThread] = new HigherFourierSeriesWeightedPeridodogramComputer(
                        fourierSeriesLength, observationDates, weights, lowestFrequency, stepFrequency,
                        indexStartFrequency, numberOfTrialFrequenciesPerThread, resetCosinSineEvery);
                break;

            default:
                // Lower
                thePeriodogramComputer[iThread] = new LowerFourierSeriesWeightedPeridodogramComputer(
                        fourierSeriesLength, observationDates, weights, lowestFrequency, stepFrequency,
                        indexStartFrequency, numberOfTrialFrequenciesPerThread, resetCosinSineEvery);
                break;
            }

            indexStartFrequency += numberOfTrialFrequenciesPerThread;
        }
    }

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
    @Override
    protected double[] combineECDFs(final int numberOfMonteCarloRealisations) throws InterruptedException {
        return combineECDFsMaximum(numberOfMonteCarloRealisations);
    }

    /**
     * Prepare the observations to the periodogram computation.
     *
     * @param inputObservations : the input observations.
     *
     * @return preProcessedObservations : The pre-processed observations.
     */
    @Override
    protected double[] preprocessObservations(final double[] inputObservations) {

        if (isUnitWeight) {
            return ObservationStatistics.subtractMean(inputObservations);
        } else {
            return ObservationStatistics.subtractMean(weights, inputObservations);
        }
    }

    /**
     * Do the needed pre-processing to the random numbers before the Monte-Carlo
     *
     * @param randomGaussianNumbers : the gaussian random numbers
     */
    @Override
    protected void preprocessRandomNumbers(final double[][] randomGaussianNumbers) {

        if (isUnitWeight) {
            for (final double[] oneNoiseRealization : randomGaussianNumbers) {
                ObservationStatistics.subtractMeanInLine(oneNoiseRealization);
            }
        } else {
            for (final double[] oneNoiseRealization : randomGaussianNumbers) {
                ObservationStatistics.subtractMeanInLine(weights, oneNoiseRealization);
            }
        }
    }
}
