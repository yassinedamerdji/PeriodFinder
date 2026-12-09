package periodfinder.module.algos;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.containers.ObservationStatistics;

/**
 * This is the entry point to select and launch the periodogram of ECDF
 * computation.
 *
 * @author Y. Damerdji
 */
public final class ConditionalEntropyPeriodogramLauncher extends PeriodogramLauncher {

    private final int numberOfPhaseBins;

    private final int numberOfFluxBins;

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid : The input grid of trial frequencies. *
     * @param dates              : the observation dates.
     */
    public ConditionalEntropyPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid,
            final int inputNumberOfPhaseBins, final int inputNumberOfFluxBins, final double[] dates) {

        this(inputFrequencyGrid, inputNumberOfPhaseBins, inputNumberOfFluxBins, dates,
                PeriodogramLauncher.DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid   : The input grid of trial frequencies.
     * @param dates                : the observation dates.
     * @param inputNumberOfThreads : the number of threads.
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

    @Override
    protected double fillStatistics(final double[] observations) {

        // Standardize observations
        return Double.NaN;
    }

    @Override
    protected void preprocessObservationInlineUnitWeights(final double[] observations) {
        ObservationStatistics.standardizeInLine(observations);
    }

    @Override
    protected double[] preprocessObservationUnitWeights(final double[] observations) {
        // Mean subtraction is not needed
        return ObservationStatistics.standardize(observations);
    }
}
