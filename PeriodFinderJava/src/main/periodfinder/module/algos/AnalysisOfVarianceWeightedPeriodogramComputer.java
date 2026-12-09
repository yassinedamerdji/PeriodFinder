package periodfinder.module.algos;

/**
 * This class implements the Analysis of Variance periodogram following:
 * Schwarzenberg-Czerny 1989MNRAS.241..153S. This is a subclass in which we
 * apply a weighting by error bars scheme.
 *
 *
 * @author Y. Damerdji
 */
final class AnalysisOfVarianceWeightedPeriodogramComputer extends AnalysisOfVariancePeriodogramComputer {

    private final double[] weights;

    /**
     * The class constructor.
     *
     * @param inputNumberOfBins             : The number of phases bins
     * @param inputObservationDates         : the observation dates.
     * @param inputLowestFrequency          : the lowest frequency in the grid of
     *                                      trial frequencies.
     * @param inputStepFrequency            : the step frequency in the grid of
     *                                      trial frequencies.
     * @param inputNumberOfShiftFrequencies : the index of start frequency for the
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
     * Compute the periodogram value. Unit weighting scheme.
     *
     * @param meanSubtractedObservations : the mean subtracted observations.
     * @param notNeeded                  : A not needed value (might be NaN)
     *
     * @return the periodogram value.
     */
    @Override
    protected double computePeriodogramValue(final double[] meanSubtractedObservations, final double notNeeded) {

        return computePeriodogramValueWeighted(weights, meanSubtractedObservations);
    }
}
