package periodfinder.module.algos;

/**
 * This class implements the least square periodogram following: Lafler & Kinman
 * 1965ApJS...11..216L.
 *
 * @author Y. Damerdji
 */
final class StetsonUnitWeightPeriodogramComputer extends StetsonPeriodogramComputer {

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
    protected StetsonUnitWeightPeriodogramComputer(final double[] inputObservationDates,
            final double inputLowestFrequency, final double inputStepFrequency, final int inputNumberOfShiftFrequencies,
            final int inputNumberOfTrialFrequencies) {

        /* Weights are not needed in this algorithm */
        super(inputObservationDates, inputLowestFrequency, inputStepFrequency, inputNumberOfShiftFrequencies,
                inputNumberOfTrialFrequencies);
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

        return computePeriodogramValueUnitWeight(gaussianRandomNumbers[indexOfRealization],
                q90InterquantileNoises[indexOfRealization]);
    }

    /**
     * Compute the periodogram value.
     *
     * @return the periodogram value of the observations.
     */
    @Override
    protected double computeObservationPeriodogramValue() {

        return computePeriodogramValueUnitWeight(theObservations, q90InterquantileObservations);
    }
}
