package periodfinder.module.algos;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.containers.ObservationStatistics;

/**
 * This is the entry point to the Conditional Entropy Periodogram, launching the
 * periodogram of ECDF computation.
 *
 * @author Y. Damerdji
 */
public final class ConditionalEntropyPeriodogramLauncher extends PeriodogramLauncher {

    /** The number of phase bins */
    private final int numberOfPhaseBins;

    /** The number of flux bins */
    private final int numberOfFluxBins;

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid     : The input grid of trial frequencies.
     * @param inputNumberOfPhaseBins : The number of phases bins
     * @param inputNumberOfFluxBins  : The number of flux bins
     * @param dates                  : the observation dates.
     */
    public ConditionalEntropyPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid,
            final int inputNumberOfPhaseBins, final int inputNumberOfFluxBins, final double[] dates) {

        this(inputFrequencyGrid, inputNumberOfPhaseBins, inputNumberOfFluxBins, dates,
                PeriodogramLauncher.DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid     : The input grid of trial frequencies.
     * @param inputNumberOfPhaseBins : The number of phases bins
     * @param inputNumberOfFluxBins  : The number of flux bins
     * @param dates                  : the observation dates.
     * @param inputNumberOfThreads   : the number of threads.
     */
    public ConditionalEntropyPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid,
            final int inputNumberOfPhaseBins, final int inputNumberOfFluxBins, final double[] dates,
            final int inputNumberOfThreads) {

        super(inputFrequencyGrid, dates, inputNumberOfThreads);

        numberOfPhaseBins = inputNumberOfPhaseBins;
        numberOfFluxBins = inputNumberOfFluxBins;

        if (numberOfThreads == 1) {
            /* No threads : build the object once */
            thePeriodogramComputer[0] = new ConditionalEntropyPeriodogramComputer(numberOfPhaseBins, numberOfFluxBins,
                    dates, lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread);
        }
    }

    /** Allocate the threads */
    @Override
    protected void allocateThreads() {

        int indexStartFrequency = 0;

        for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {

            thePeriodogramComputer[iThread] = new ConditionalEntropyPeriodogramComputer(numberOfPhaseBins,
                    numberOfFluxBins, observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                    numberOfTrialFrequenciesPerThreadPlusOne);

            indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
        }

        for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {

            thePeriodogramComputer[iThread] = new ConditionalEntropyPeriodogramComputer(numberOfPhaseBins,
                    numberOfFluxBins, observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                    numberOfTrialFrequenciesPerThread);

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
        return combineECDFsMinimum(numberOfMonteCarloRealisations);
    }

    /**
     * Fill the statistics.
     *
     * @param observations : The observations.
     *
     * @return Nothing in this case (all has been done in the preparation of
     *         observations).
     */
    @Override
    protected double fillStatistics(final double[] observations) {
        return Double.NaN;
    }

    /**
     * Preprocessing of the observations. We standardize the observations = subtract
     * the minimum and divide by the range. The modifications are inline.
     *
     * @param observations : The observations.
     *
     */
    @Override
    protected void preprocessObservationInlineUnitWeights(final double[] observations) {
        ObservationStatistics.standardizeInLine(observations);
    }

    /**
     * Preprocessing of the observations. We standardize the observations = subtract
     * the minimum and divide by the range.
     *
     * @param observations : The observations.
     *
     * @return The standardized observations.
     *
     */
    @Override
    protected double[] preprocessObservationUnitWeights(final double[] observations) {
        return ObservationStatistics.standardize(observations);
    }
}
