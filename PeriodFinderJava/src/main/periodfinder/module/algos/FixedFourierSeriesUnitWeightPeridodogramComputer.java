package periodfinder.module.algos;

import periodfinder.module.containers.ObservationStatistics;

/**
 * This class implements the least square periodogram following :
 *
 * Heck, A.; Manfroid, J.; Mersch, G., 1985A%26AS...59...63H.
 *
 * Reinvented by Zechmeister and Kurster 2009A%26A...496..577Z.
 *
 * @author Y. Damerdji
 */
class FixedFourierSeriesUnitWeightPeridodogramComputer extends FixedFourierSeriesPeridodogramComputer {

    /**
     * The class constructor.
     *
     * @param inputObservationDates         : The observation dates.
     * @param inputNormalizedWeights        : The observation normalized weights.
     * @param inputStartFrequency           : The start frequency in the grid of
     *                                      trial frequencies.
     * @param inputStepFrequency            : The step frequency in the grid of
     *                                      trial frequencies.
     * @param inputIndexStartFrequency      : The index of start frequency for the
     *                                      current thread in the grid of trial
     *                                      frequencies.
     * @param inputNumberOfTrialFrequencies : The number of trial frequencies for
     *                                      this thread.
     * @param inputResetCosinSineEvery      : We use optimization formula to compute
     *                                      cos(phase) and sin(phase). This number
     *                                      indicates the number of loops with
     *                                      optimized sinus and cosinus.
     */
    FixedFourierSeriesUnitWeightPeridodogramComputer(final int inputFourierSeriesLength,
            final double[] inputObservationDates, final double inputLowestFrequency, final double inputStepFrequency,
            final int inputNumberOfShiftFrequencies, final int inputNumberOfTrialFrequencies,
            final int inputResetCosinSineEvery) {

        super(inputFourierSeriesLength, inputObservationDates, inputLowestFrequency, inputStepFrequency,
                inputNumberOfShiftFrequencies, inputNumberOfTrialFrequencies, inputResetCosinSineEvery);
    }

    @Override
    protected void computeSecondSide(final double[] meanSubtractedObservations, final int iRow) {

        computeSecondSideUnitWeight(meanSubtractedObservations, iRow);
    }

    /**
     * Compute the cos(phases), sin(phases)
     *
     * @param frequency : the input frequency
     */
    @Override
    protected final void computeTrigonometricNumbers(final double frequency) {

        computeTrigonometricNumbersUnitWeight(frequency);
    }

    /**
     * Shuffle the observations
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     * @param indexShift         : The index of shift when we shuffle (rotate)the
     *                           observations
     */
    @Override
    protected void doObservationShuffle(final double[][] copyOfObservations, final int indexShift) {

        doObservationShuffleUnitWeight(copyOfObservations, indexShift);
    }

    /**
     * Fill the Curvature matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    @Override
    protected final boolean fillAndDecomposeCurvatureMatrix(final int iHarStart, final int iHarEnd) {

        return fillAndDecomposeCurvatureMatrixUnitWeight(iHarStart, iHarEnd);
    }

    /**
     * Fill the Jacobian matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    @Override
    protected final void fillJacobianMatrix(final int iHarStart, final int iHarEnd) {

        fillJacobianMatrixUnitWeight(iHarStart, iHarEnd);
    }

    /**
     * Fill the statistics related to the observations
     */
    @Override
    protected void fillObservationStatistics() {

        varianceOfObservations = ObservationStatistics.computeVariance(theObservations);
    }

    /**
     * Fill the statistics related to Ggaussian numbers
     */
    @Override
    protected void fillRandomNumbersStatistics() {

        varianceOfNoises = new double[numberOfMonteCarloRealizations];

        for (int iMC = 0; iMC < numberOfMonteCarloRealizations; iMC++) {
            varianceOfNoises[iMC] = ObservationStatistics.computeVariance(gaussianRandomNumbers[iMC]);
        }
    }

    /**
     * Make a copy for observations for shuffle
     *
     * @return a copy of the observations (and the weights if the computation is
     *         weighted).
     */
    @Override
    protected double[][] makeCopyOfObservationsForShuffle() {

        return makeCopyOfObservationsForShuffleUnitWeight();
    }

    /**
     * Reset the observations for shuffle
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     */
    @Override
    protected void resetObservationsForShuffle(final double[][] copyOfObservations) {
        resetObservationsForShuffleUnitWeight(copyOfObservations);
    }

    /**
     * Increase the sinus(phases) and cosin(phases) arrays To avoid computing cos
     * and sin trigonometric function we use the properties : cos(a + b) = cos(a)
     * cos(b) - sin(a) sin(b) sin(a + b) = sin(a) cos(b) + cos(a) sin(b)
     */
    @Override
    protected final void updateTrigonometricNumbers() {

        updateTrigonometricNumbersUnitWeight();
    }
}
