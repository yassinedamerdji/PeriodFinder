package periodfinder.module.algos;

/**
 * This class implements the least square periodogram following: Lafler & Kinman
 * 1965ApJS...11..216L.
 *
 * @author Y. Damerdji
 */
final class AnalysisOfVarianceWeightedPeriodogramComputer extends AnalysisOfVariancePeriodogramComputer {

    private final double[] weights;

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
    protected AnalysisOfVarianceWeightedPeriodogramComputer(final int inputNumberOfBins,
            final double[] inputObservationDates, final double[] inputWeights, final double inputLowestFrequency,
            final double inputStepFrequency, final int inputNumberOfShiftFrequencies,
            final int inputNumberOfTrialFrequencies) {

        /* Weights are not needed in this algorithm */
        super(inputNumberOfBins, inputObservationDates, inputLowestFrequency, inputStepFrequency,
                inputNumberOfShiftFrequencies, inputNumberOfTrialFrequencies);

        weights = inputWeights;
    }

    /**
     * Compute the periodogram value.
     *
     * @return the periodogram value.
     */
    @Override
    protected double computePeriodogramValue(final double[] meanSubtractedObservations, final double notNeeded) {

        return computePeriodogramValueWeighted(weights, meanSubtractedObservations);
    }
}
