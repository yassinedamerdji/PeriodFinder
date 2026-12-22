package periodfinder.module.algos;

import periodfinder.module.tools.UsefulFunctions;

/**
 * This class implements the least square periodogram following :
 *
 * Heck, A.; Manfroid, J.; Mersch, G., 1985A%26AS...59...63H.
 *
 * Reinvented by Zechmeister and Kurster 2009A%26A...496..577Z.
 *
 * @author Y. Damerdji
 */
abstract class HigherFourierSeriesPeridodogramComputer extends FourierSeriesPeridodogramComputer {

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
    HigherFourierSeriesPeridodogramComputer(final int inputFourierSeriesLength, final double[] inputObservationDates,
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

        double bestChiSquare = theVariance;
        final int degreeOfFreedomVariance = numberOfObservations - 1;
        double bestSpectrumValue = 0.;
        int bestDegreeOfFreedom = degreeOfFreedomVariance;
        int newDegreeOfFreedom = degreeOfFreedomVariance;

        for (int iHar = 1; iHar <= effectiveFourierSeriesLength; iHar++) {

            final int iRowStart = 2 * (iHar - 1);
            final int iRowEnd = iRowStart + 1;

            for (int iRow = iRowStart; iRow <= iRowEnd; iRow++) {

                computeSecondSide(meanSubtractedObservations, iRow);
            }

            solveByCholeskyDecomposition(iRowStart, iRowEnd);

            final double spectrumValue = finalizePeridogramComputation(iRowEnd);

            final double newChiSquare = theVariance - spectrumValue;
            newDegreeOfFreedom -= 2;

            final double theProbability = UsefulFunctions.computeProbabilityOfNestedModels(bestChiSquare, newChiSquare,
                    bestDegreeOfFreedom, newDegreeOfFreedom);

            if (theProbability >= PROBABILITY_THRESHOLD) {
                bestSpectrumValue = spectrumValue;
                bestDegreeOfFreedom = newDegreeOfFreedom;
                bestChiSquare = newChiSquare;
            }
        }

        if (bestDegreeOfFreedom == degreeOfFreedomVariance) {

            // bestSpectrumValue = 0.
            return 0.;

        } else {

            // Because of the F-Test, the F-variable will present discontinuities. We
            // compute
            // the normalized power instead
            // return bestSpectrumValue * ratioOfDoF / (theVariance - bestSpectrumValue);
            return bestSpectrumValue / theVariance;
        }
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

        effectiveFourierSeriesLength = 0;

        for (int iHar = 1; iHar <= fourierSeriesLength; iHar++) {

            /* Fill the curvature matrix and compute its Cholesky decomposition */
            final boolean doesDiverge = fillAndDecomposeCurvatureMatrix(iHar, iHar);

            if (doesDiverge) {
                break;
            }

            effectiveFourierSeriesLength = iHar;
        }
    }
}
