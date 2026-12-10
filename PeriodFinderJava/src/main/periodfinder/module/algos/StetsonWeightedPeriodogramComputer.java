package periodfinder.module.algos;

/**
 * This class implements the least square periodogram following: Lafler & Kinman
 * 1965ApJS...11..216L.
 *
 * @author Y. Damerdji
 */
final class StetsonWeightedPeriodogramComputer extends StetsonPeriodogramComputer {

    /** The observation normalized weights. */
    private final double[] squareErrorBars;

    /**
     * The class constructor.
     *
     * @param inputObservationDates         : the observation dates.
     * @param startFrequency                : the start frequency in the grid of
     *                                      trial frequencies.
     * @param stepFrequency                 : the step frequency in the grid of
     *                                      trial frequencies.
     * @param indexStartFrequency           : the index of start frequency for the
     *                                      current thread in the grid of trial
     *                                      frequencies.
     * @param inputNumberOfTrialFrequencies : the number of trial frequencies for
     *                                      the current thread.
     */
    protected StetsonWeightedPeriodogramComputer(final double[] inputObservationDates, final double[] inputErrorBars,
            final double inputLowestFrequency, final double inputStepFrequency, final int inputNumberOfShiftFrequencies,
            final int inputNumberOfTrialFrequencies) {

        /* Weights are not needed in this algorithm */
        super(inputObservationDates, inputLowestFrequency, inputStepFrequency, inputNumberOfShiftFrequencies,
                inputNumberOfTrialFrequencies);

        squareErrorBars = new double[numberOfObservations];

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {
            squareErrorBars[iMes] = inputErrorBars[iMes] * inputErrorBars[iMes];
        }
    }

    /**
     * Compute the periodogram value of the noise realizations.
     *
     * @param indexOfRealization : The index of gaussian noise realization.
     *
     * @return the periodogram value of the noise realizations.
     */
    @Override
    protected double computeNoisePeriodogramValue(final int indexOfRealization) {

        return computePeriodogramValueWeighted(gaussianRandomNumbers[indexOfRealization], squareErrorBars,
                q90InterquantileNoises[indexOfRealization]);
    }

    /**
     * Compute the periodogram value.
     *
     * @return the periodogram value of the observations.
     */
    @Override
    protected double computeObservationPeriodogramValue() {

        return computePeriodogramValueWeighted(theObservations, squareErrorBars, q90InterquantileObservations);
    }
}
