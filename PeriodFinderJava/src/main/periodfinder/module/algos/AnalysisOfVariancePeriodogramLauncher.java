package periodfinder.module.algos;

import periodfinder.module.containers.FrequencyGrid;
import periodfinder.module.containers.ObservationStatistics;

/**
 * This is the entry point to the Analysis Of Variance Periodogram, launching
 * the periodogram of ECDF computation.
 *
 * Schwarzenberg-Czerny 1989MNRAS.241..153S
 *
 * @author Y. Damerdji
 */
public final class AnalysisOfVariancePeriodogramLauncher extends PeriodogramLauncher {

    /** The number of phase bins */
    private final int numberOfBins;

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid : The input grid of trial frequencies.
     * @param inputNumberOfBins  : The number of phases bins
     * @param dates              : the observation dates.
     */
    public AnalysisOfVariancePeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final int inputNumberOfBins,
            final double[] dates) {

        this(inputFrequencyGrid, inputNumberOfBins, dates, PeriodogramLauncher.DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid : The input grid of trial frequencies.
     * @param inputNumberOfBins  : The number of phases bins
     * @param dates              : the observation dates.
     * @param errorBars          : The error bars.
     */
    public AnalysisOfVariancePeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final int inputNumberOfBins,
            final double[] dates, final double[] errorBars) {

        this(inputFrequencyGrid, inputNumberOfBins, dates, errorBars, PeriodogramLauncher.DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor. Error bar weighting case.
     *
     * @param inputFrequencyGrid   : The input grid of trial frequencies.
     * @param inputNumberOfBins    : The number of phases bins
     * @param dates                : the observation dates.
     * @param errorBars            : The error bars.
     * @param inputNumberOfThreads : the number of threads.
     */
    public AnalysisOfVariancePeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final int inputNumberOfBins,
            final double[] dates, final double[] errorBars, final int inputNumberOfThreads) {

        super(inputFrequencyGrid, dates, errorBars, inputNumberOfThreads, true);

        numberOfBins = inputNumberOfBins;

        if (numberOfThreads == 1) {
            /* No threads : build the object once */
            thePeriodogramComputer[0] = new AnalysisOfVarianceWeightedPeriodogramComputer(numberOfBins, dates, weights,
                    lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread);
        }
    }

    /**
     * The class constructor. Unit weighting case.
     *
     * @param inputFrequencyGrid   : The input grid of trial frequencies.
     * @param inputNumberOfBins    : The number of phases bins
     * @param dates                : the observation dates.
     * @param inputNumberOfThreads : the number of threads.
     */
    public AnalysisOfVariancePeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final int inputNumberOfBins,
            final double[] dates, final int inputNumberOfThreads) {

        super(inputFrequencyGrid, dates, inputNumberOfThreads);

        numberOfBins = inputNumberOfBins;

        if (numberOfThreads == 1) {
            /* No threads : build the object once */
            thePeriodogramComputer[0] = new AnalysisOfVarianceUnitWeightPeriodogramComputer(numberOfBins, dates,
                    lowestFrequency, stepFrequency, 0, numberOfTrialFrequenciesPerThread);
        }
    }

    /** Allocate the threads */
    @Override
    protected void allocateThreads() {

        if (isUnitWeight) {

            int indexStartFrequency = 0;

            for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {

                thePeriodogramComputer[iThread] = new AnalysisOfVarianceUnitWeightPeriodogramComputer(numberOfBins,
                        observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThreadPlusOne);

                indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
            }

            for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {

                thePeriodogramComputer[iThread] = new AnalysisOfVarianceUnitWeightPeriodogramComputer(numberOfBins,
                        observationDates, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThread);

                indexStartFrequency += numberOfTrialFrequenciesPerThread;
            }

        } else {

            int indexStartFrequency = 0;

            for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {

                thePeriodogramComputer[iThread] = new AnalysisOfVarianceWeightedPeriodogramComputer(numberOfBins,
                        observationDates, weights, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThreadPlusOne);

                indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
            }

            for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {
                thePeriodogramComputer[iThread] = new AnalysisOfVarianceWeightedPeriodogramComputer(numberOfBins,
                        observationDates, weights, lowestFrequency, stepFrequency, indexStartFrequency,
                        numberOfTrialFrequenciesPerThread);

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
