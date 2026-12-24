package periodfinder.module.algos;

import periodfinder.module.containers.FrequencyGrid;

/**
 * This is the entry point to select and launch the periodogram of ECDF
 * computation.
 *
 * Stetson 1996PASP..108..851S.
 *
 * @author Y. Damerdji
 */
public final class StetsonPeriodogramLauncher extends PeriodogramLauncher {

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid : The input grid of trial frequencies. *
     * @param dates              : the observation dates.
     */
    public StetsonPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates) {

        this(inputFrequencyGrid, dates, PeriodogramLauncher.DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid : The input grid of trial frequencies. *
     * @param dates              : the observation dates.
     * @param inputErrorBars     : the error bars.
     */
    public StetsonPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final double[] inputErrorBars) {

        this(inputFrequencyGrid, dates, inputErrorBars, PeriodogramLauncher.DEFAULT_NUMBER_OF_THREADS);
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid   : The input grid of trial frequencies.
     * @param dates                : the observation dates.
     * @param inputErrorBars       : the error bars.
     * @param inputNumberOfThreads : the number of threads.
     */
    public StetsonPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final double[] inputErrorBars, final int inputNumberOfThreads) {

        super(inputFrequencyGrid, dates, inputErrorBars, inputNumberOfThreads, false);

        if (numberOfThreads == 1) {
            /* No threads : build the object once */
            thePeriodogramComputer[0] = new StetsonWeightedPeriodogramComputer(dates, errorBars, lowestFrequency,
                    stepFrequency, 0, numberOfTrialFrequenciesPerThread);
        }
    }

    /**
     * The class constructor
     *
     * @param inputFrequencyGrid   : The input grid of trial frequencies.
     * @param dates                : the observation dates.
     * @param inputNumberOfThreads : the number of threads.
     */
    public StetsonPeriodogramLauncher(final FrequencyGrid inputFrequencyGrid, final double[] dates,
            final int inputNumberOfThreads) {

        super(inputFrequencyGrid, dates, inputNumberOfThreads);

        if (numberOfThreads == 1) {
            /* No threads : build the object once */
            thePeriodogramComputer[0] = new StetsonUnitWeightPeriodogramComputer(dates, lowestFrequency, stepFrequency,
                    0, numberOfTrialFrequenciesPerThread);
        }
    }

    /** Allocate the threads */
    @Override
    protected void allocateThreads() {

        if (isUnitWeight) {

            int indexStartFrequency = 0;

            for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {

                thePeriodogramComputer[iThread] = new StetsonUnitWeightPeriodogramComputer(observationDates,
                        lowestFrequency, stepFrequency, indexStartFrequency, numberOfTrialFrequenciesPerThreadPlusOne);

                indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
            }

            for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {

                thePeriodogramComputer[iThread] = new StetsonUnitWeightPeriodogramComputer(observationDates,
                        lowestFrequency, stepFrequency, indexStartFrequency, numberOfTrialFrequenciesPerThread);

                indexStartFrequency += numberOfTrialFrequenciesPerThread;
            }

        } else {

            int indexStartFrequency = 0;

            for (int iThread = 0; iThread < numberOfThreadsOneFrequencyMore; iThread++) {

                thePeriodogramComputer[iThread] = new StetsonWeightedPeriodogramComputer(observationDates, errorBars,
                        lowestFrequency, stepFrequency, indexStartFrequency, numberOfTrialFrequenciesPerThreadPlusOne);

                indexStartFrequency += numberOfTrialFrequenciesPerThreadPlusOne;
            }

            for (int iThread = numberOfThreadsOneFrequencyMore; iThread < numberOfThreads; iThread++) {

                thePeriodogramComputer[iThread] = new StetsonWeightedPeriodogramComputer(observationDates, errorBars,
                        lowestFrequency, stepFrequency, indexStartFrequency, numberOfTrialFrequenciesPerThread);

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
        return combineECDFsMinimum(numberOfMonteCarloRealisations);
    }

    /**
     * Prepare the observations to the periodogram computation.
     *
     * @param inputObservations : the input observations.
     *
     * @param inputObservations : Nothing to do here.
     */
    @Override
    protected double[] preprocessObservations(final double[] inputObservations) {

        return inputObservations;
    }

    /**
     * Do the needed pre-processing to the random numbers before the Monte-Carlo
     *
     * @param randomGaussianNumbers : the gaussian random numbers
     */
    @Override
    protected void preprocessRandomNumbers(final double[][] randomGaussianNumbers) {
        // Nothing to do
    }
}
