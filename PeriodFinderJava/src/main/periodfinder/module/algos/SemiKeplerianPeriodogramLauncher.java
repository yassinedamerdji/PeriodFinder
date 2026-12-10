package periodfinder.module.algos;

import static periodfinder.module.algos.FourierSeriesPeridodogramLauncher.RESET_COSINE_SINE_EVERY_DEFAULT;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.containers.ObservationStatistics;
import periodfinder.module.kepler.PrecomputedTrueAnomalies;

/**
 * This is the entry point to select and launch the periodogram of ECDF
 * computation.
 *
 * @author Y. Damerdji
 */
public final class SemiKeplerianPeriodogramLauncher extends PeriodogramLauncher {

    /** The precomputed true anomalies */
    private final PrecomputedTrueAnomalies precomputedTrueAnomalies;

    /** The number of frequencies with cos and sin optimization */
    private final int resetCosinSineEvery;

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid : The input grid of trial frequencies.
     * @param dates              : the observation dates.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates) {

        this(inputFrequencyGrid, dates, new PrecomputedTrueAnomalies(), RESET_COSINE_SINE_EVERY_DEFAULT,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid : The input grid of trial frequencies.
     * @param dates              : the observation dates.
     * @param errorBars          : the observation error bars.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final double[] errorBars) {

        this(inputFrequencyGrid, dates, errorBars, new PrecomputedTrueAnomalies(), RESET_COSINE_SINE_EVERY_DEFAULT,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param errorBars                : the observation error bars.
     * @param inputResetCosinSineEvery : We use optimization formula to compute
     *                                 cos(phase) and sin(phase). This number
     *                                 indicates the number of loops with optimized
     *                                 sinus and cosinus.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final double[] errorBars, final int inputResetCosinSineEvery) {

        this(inputFrequencyGrid, dates, errorBars, new PrecomputedTrueAnomalies(), inputResetCosinSineEvery,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param errorBars                : the observation error bars.
     * @param inputResetCosinSineEvery : We use optimization formula to compute
     *                                 cos(phase) and sin(phase). This number
     *                                 indicates the number of loops with optimized
     *                                 sinus and cosinus.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final double[] errorBars, final int inputResetCosinSineEvery, final int inputNumberOfThreads) {

        this(inputFrequencyGrid, dates, errorBars, new PrecomputedTrueAnomalies(), inputResetCosinSineEvery,
                inputNumberOfThreads);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid            : The input grid of trial frequencies.
     * @param dates                         : the observation dates.
     * @param errorBars                     : the observation error bars.
     * @param inputPrecomputedTrueAnomalies : The track table of cosine and sine of
     *                                      true anomalies.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final double[] errorBars, final PrecomputedTrueAnomalies inputPrecomputedTrueAnomalies) {

        this(inputFrequencyGrid, dates, errorBars, inputPrecomputedTrueAnomalies, RESET_COSINE_SINE_EVERY_DEFAULT,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid            : The input grid of trial frequencies.
     * @param dates                         : the observation dates.
     * @param errorBars                     : the observation error bars.
     * @param inputPrecomputedTrueAnomalies : The track table of cosine and sine of
     *                                      true anomalies.
     * @param inputResetCosinSineEvery      : We use optimization formula to compute
     *                                      cos(phase) and sin(phase). This number
     *                                      indicates the number of loops with
     *                                      optimized sinus and cosinus.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final double[] errorBars, final PrecomputedTrueAnomalies inputPrecomputedTrueAnomalies,
            final int inputResetCosinSineEvery) {

        this(inputFrequencyGrid, dates, errorBars, inputPrecomputedTrueAnomalies, inputResetCosinSineEvery,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid            : The input grid of trial frequencies.
     * @param dates                         : the observation dates.
     * @param inputErrorBars                : the observation error bars.
     * @param inputPrecomputedTrueAnomalies : The track table of cosine and sine of
     *                                      true anomalies.
     * @param inputResetCosinSineEvery      : We use optimization formula to compute
     *                                      cos(phase) and sin(phase). This number
     *                                      indicates the number of loops with
     *                                      optimized sinus and cosinus.
     * @param inputNumberOfThreads          : the number of threads.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final double[] inputErrorBars, final PrecomputedTrueAnomalies inputPrecomputedTrueAnomalies,
            final int inputResetCosinSineEvery, final int inputNumberOfThreads) {

        super(inputFrequencyGrid, dates, inputErrorBars, inputNumberOfThreads, true);

        precomputedTrueAnomalies = inputPrecomputedTrueAnomalies;
        resetCosinSineEvery = inputResetCosinSineEvery;

        if (numberOfThreads == 1) {
            thePeriodogramComputer[0] = new SemiKeplerianWeightedPeriodogramComputer(observationDates, weights,
                    precomputedTrueAnomalies, lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread,
                    resetCosinSineEvery);
        }
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param errorBars                : the observation error bars.
     * @param inputResetCosinSineEvery : We use optimization formula to compute
     *                                 cos(phase) and sin(phase). This number
     *                                 indicates the number of loops with optimized
     *                                 sinus and cosinus.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final int inputResetCosinSineEvery) {

        this(inputFrequencyGrid, dates, new PrecomputedTrueAnomalies(), inputResetCosinSineEvery,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid       : The input grid of trial frequencies.
     * @param dates                    : the observation dates.
     * @param errorBars                : the observation error bars.
     * @param inputResetCosinSineEvery : We use optimization formula to compute
     *                                 cos(phase) and sin(phase). This number
     *                                 indicates the number of loops with optimized
     *                                 sinus and cosinus.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final int inputResetCosinSineEvery, final int inputNumberOfThreads) {

        this(inputFrequencyGrid, dates, new PrecomputedTrueAnomalies(), inputResetCosinSineEvery, inputNumberOfThreads);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid            : The input grid of trial frequencies.
     * @param dates                         : the observation dates.
     * @param errorBars                     : the observation error bars.
     * @param inputPrecomputedTrueAnomalies : The track table of cosine and sine of
     *                                      true anomalies.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final PrecomputedTrueAnomalies inputPrecomputedTrueAnomalies) {

        this(inputFrequencyGrid, dates, inputPrecomputedTrueAnomalies, RESET_COSINE_SINE_EVERY_DEFAULT,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid            : The input grid of trial frequencies.
     * @param dates                         : the observation dates.
     * @param errorBars                     : the observation error bars.
     * @param inputPrecomputedTrueAnomalies : The track table of cosine and sine of
     *                                      true anomalies.
     * @param inputResetCosinSineEvery      : We use optimization formula to compute
     *                                      cos(phase) and sin(phase). This number
     *                                      indicates the number of loops with
     *                                      optimized sinus and cosinus.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final PrecomputedTrueAnomalies inputPrecomputedTrueAnomalies, final int inputResetCosinSineEvery) {

        this(inputFrequencyGrid, dates, inputPrecomputedTrueAnomalies, inputResetCosinSineEvery,
                DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid            : The input grid of trial frequencies.
     * @param dates                         : the observation dates.
     * @param inputErrorBars                : the observation error bars.
     * @param inputPrecomputedTrueAnomalies : The track table of cosine and sine of
     *                                      true anomalies.
     * @param inputResetCosinSineEvery      : We use optimization formula to compute
     *                                      cos(phase) and sin(phase). This number
     *                                      indicates the number of loops with
     *                                      optimized sinus and cosinus.
     * @param inputNumberOfThreads          : the number of threads.
     */
    public SemiKeplerianPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final PrecomputedTrueAnomalies inputPrecomputedTrueAnomalies, final int inputResetCosinSineEvery,
            final int inputNumberOfThreads) {

        super(inputFrequencyGrid, dates, inputNumberOfThreads);

        precomputedTrueAnomalies = inputPrecomputedTrueAnomalies;
        resetCosinSineEvery = inputResetCosinSineEvery;

        if (numberOfThreads == 1) {
            thePeriodogramComputer[0] = new SemiKeplerianUnitWeightPeriodogramComputer(observationDates,
                    precomputedTrueAnomalies, lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread,
                    resetCosinSineEvery);
        }
    }

    /** Allocate the threads */
    @Override
    protected void allocateThreads() {

        if (isUnitWeight) {

            int indexStartFrequency = 0;

            for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {

                thePeriodogramComputer[iThread] = new SemiKeplerianUnitWeightPeriodogramComputer(observationDates,
                        precomputedTrueAnomalies, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThreadPlusOne, resetCosinSineEvery);

                indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
            }

            for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {

                thePeriodogramComputer[iThread] = new SemiKeplerianUnitWeightPeriodogramComputer(observationDates,
                        precomputedTrueAnomalies, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThread, resetCosinSineEvery);

                indexStartFrequency += numberOfTrialFrequenciesPerThread;
            }

        } else {

            int indexStartFrequency = 0;

            for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {

                thePeriodogramComputer[iThread] = new SemiKeplerianWeightedPeriodogramComputer(observationDates,
                        weights, precomputedTrueAnomalies, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThreadPlusOne, resetCosinSineEvery);

                indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
            }

            for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {

                thePeriodogramComputer[iThread] = new SemiKeplerianWeightedPeriodogramComputer(observationDates,
                        weights, precomputedTrueAnomalies, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThread, resetCosinSineEvery);

                indexStartFrequency += numberOfTrialFrequenciesPerThread;
            }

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
            for (int iMC = 0; iMC < randomGaussianNumbers.length; iMC++) {
                ObservationStatistics.subtractMeanInLine(randomGaussianNumbers[iMC]);
            }
        } else {
            for (int iMC = 0; (iMC < randomGaussianNumbers.length); iMC++) {
                ObservationStatistics.subtractMeanInLine(weights, randomGaussianNumbers[iMC]);
            }
        }
    }
}
