package periodfinder.module.algos;

/**
 * This class implements the least square periodogram following :
 *
 * Heck, A.; Manfroid, J.; Mersch, G., 1985A%26AS...59...63H.
 *
 * Reinvented by Zechmeister and Kurster 2009A%26A...496..577Z.
 *
 * @author Y. Damerdji
 */
abstract class FixedFourierSeriesPeridodogramComputer extends FourierSeriesPeridodogramComputer {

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
    FixedFourierSeriesPeridodogramComputer(final int inputFourierSeriesLength, final double[] inputObservationDates,
            final double inputLowestFrequency, final double inputStepFrequency, final int inputNumberOfShiftFrequencies,
            final int inputNumberOfTrialFrequencies, final int inputResetCosinSineEvery) {

        super(inputFourierSeriesLength, inputObservationDates, inputLowestFrequency, inputStepFrequency,
                inputNumberOfShiftFrequencies, inputNumberOfTrialFrequencies, inputResetCosinSineEvery);
    }

    /**
     * Get the periodogram array.
     *
     * @return the periodogram array.
     */
    @Override
    protected double computePeriodogramValue(final double[] meanSubtractedObservations, final double theVariance) {

        final int iRowEnd = 2 * effectiveFourierSeriesLength - 1;

        for (int iRow = 0; iRow <= iRowEnd; iRow++) {

            computeSecondSide(meanSubtractedObservations, iRow);
        }

        solveByCholeskyDecomposition(0, iRowEnd);

        final double spectrumValue = finalizePeridogramComputation(iRowEnd);

        return spectrumValue * ratioOfDoF / (theVariance - spectrumValue);
    }

    /**
     * Compute the curvature matrix and its Cholesky decomposition
     *
     * @return the number of terms for which the matrix is still well-conditionned.
     */
    @Override
    protected final void decomposeAlgebraicSystem() {

        /* Fill the Jacobian matrix */
        fillJacobianMatrix(1, fourierSeriesLength);

        /* Fill the curvature matrix and compute its Cholesky decomposition */
        final boolean doesDiverge = fillAndDecomposeCurvatureMatrix(1, fourierSeriesLength);

        if (doesDiverge) {
            effectiveFourierSeriesLength = 0;
        } else {
            effectiveFourierSeriesLength = fourierSeriesLength;
        }
    }
}
