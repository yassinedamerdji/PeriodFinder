package periodfinder.module.algos;

import java.util.Arrays;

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
class FixedFourierSeriesWeightedPeridodogramComputer extends FixedFourierSeriesPeridodogramComputer {

    protected final double[] normalizedWeights;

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
    FixedFourierSeriesWeightedPeridodogramComputer(final int inputFourierSeriesLength,
            final double[] inputObservationDates, final double[] inputNormalizedWeights,
            final double inputLowestFrequency, final double inputStepFrequency, final int inputNumberOfShiftFrequencies,
            final int inputNumberOfTrialFrequencies, final int inputResetCosinSineEvery) {

        super(inputFourierSeriesLength, inputObservationDates, inputLowestFrequency, inputStepFrequency,
                inputNumberOfShiftFrequencies, inputNumberOfTrialFrequencies, inputResetCosinSineEvery);

        /* Must clone to avoid multi-threads issues in the shuffling CDF */
        normalizedWeights = inputNormalizedWeights.clone();
    }

    /**
     * Compute the mean of the Jacobian matrix
     */
    @Override
    protected final void computeMeanOfJacobian() {

        computeMeanOfJacobianWeighted(normalizedWeights);
    }

    @Override
    protected void computeSecondSide(final double[] meanSubtractedObservations, final int iRow) {

        computeSecondSideWeighted(normalizedWeights, meanSubtractedObservations, iRow);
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

        doObservationShuffleWeighted(copyOfObservations, normalizedWeights, indexShift);
    }

    /**
     * Fill the Curvature matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    @Override
    protected final boolean fillAndDecomposeCurvatureMatrix(final int iHarStart, final int iHarEnd) {

        return fillAndDecomposeCurvatureMatrixWeighted(iHarStart, iHarEnd, normalizedWeights);
    }

    /**
     * Fill the Jacobian matrix.
     *
     * @param iHarStart : the index of first the harmonic to consider.
     * @param iHarEnd   : the index of last the harmonic to consider.
     */
    @Override
    protected final void fillJacobianMatrix(final int iHarStart, final int iHarEnd) {

        fillJacobianMatrixWeighted(iHarStart, iHarEnd, normalizedWeights);
    }

    /**
     * Fill the statistics related to the observations
     */
    @Override
    protected void fillObservationStatistics() {

        varianceOfObservations = ObservationStatistics.computeVariance(normalizedWeights, theObservations);
    }

    /**
     * Fill the statistics related to Ggaussian numbers
     */
    @Override
    protected void fillRandomNumbersStatistics() {

        varianceOfNoises = new double[numberOfMonteCarloRealizations];

        for (int iMC = 0; iMC < numberOfMonteCarloRealizations; iMC++) {
            varianceOfNoises[iMC] = ObservationStatistics.computeVariance(normalizedWeights,
                    gaussianRandomNumbers[iMC]);
        }
    }

    /**
     * Loop over frequencies to compute the periodogram.
     *
     * Because the shuffle acts also on the x-axis, the implementation is very
     * different than unit weight
     */
    @Override
    protected void loopFrequenciesShuffleECDF() {

        Arrays.fill(theECDF, 0.);

        /* Create a copy of the observation */
        final double[][] copyOfObservations = makeCopyOfObservationsForShuffle();

        for (int indexCycle = 0; indexCycle < numberOfFullCycles; indexCycle++) {

            final double startLoopFrequency = lowestFrequency
                    + (indexCycle * resetCosinSineEvery + numberOfShiftFrequencies) * stepFrequency;
            fillCosineSinePhases(startLoopFrequency);

            for (int indexRepet = 0; indexRepet < resetCosinSineEvery; indexRepet++) {

                currentFrequency = startLoopFrequency + indexRepet * stepFrequency;

                /* Loop over shuffling steps */
                int iMC = 0;
                while (iMC < numberOfMonteCarloRealizations) {

                    /* Do a complete rotation of the observations */
                    final int iMCPlusOne = iMC + 1;
                    doObservationShuffle(copyOfObservations, iMCPlusOne);

                    theCholeskyDecomposition.reset();

                    /* The weights are also shuffled, must redo this computation also */
                    computeMeanOfJacobianWeighted(normalizedWeights);

                    /* Compute the curvature matrix and its decomposition */
                    decomposeAlgebraicSystem();

                    if (effectiveFourierSeriesLength > 0) {

                        final double theDistance = computeObservationPeriodogramValue();

                        if (theECDF[iMC] < theDistance) {
                            theECDF[iMC] = theDistance;
                        }
                    }

                    iMC = iMCPlusOne;
                }

                /* Update trigonometric numbers */
                updateTrigonometricNumbers();
            }
        }

        final double startLoopFrequency = lowestFrequency
                + (numberOfFullCycles * resetCosinSineEvery + numberOfShiftFrequencies) * stepFrequency;
        fillCosineSinePhases(startLoopFrequency);

        for (int indexRepet = 0; indexRepet < numberOfRemainingCycles; indexRepet++) {

            currentFrequency = startLoopFrequency + indexRepet * stepFrequency;

            /* Loop over shuffling steps */
            int iMC = 0;
            while (iMC < numberOfMonteCarloRealizations) {

                /* Do a complete rotation of the observations */
                final int iMCPlusOne = iMC + 1;
                doObservationShuffle(copyOfObservations, iMCPlusOne);

                theCholeskyDecomposition.reset();

                /* The weights are also shuffled, must redo this computation also */
                computeMeanOfJacobianWeighted(normalizedWeights);

                /* Compute the curvature matrix and its decomposition */
                decomposeAlgebraicSystem();

                if (effectiveFourierSeriesLength > 0) {

                    final double theDistance = computeObservationPeriodogramValue();

                    if (theECDF[iMC] < theDistance) {
                        theECDF[iMC] = theDistance;
                    }
                }

                iMC = iMCPlusOne;
            }

            /* Update trigonometric numbers */
            updateTrigonometricNumbers();
        }

        /* Reset the observations to their original state */
        resetObservationsForShuffle(copyOfObservations);
    }

    /**
     * Make a copy for observations for shuffle
     *
     * @return a copy of the observations (and the weights if the computation is
     *         weighted).
     */
    @Override
    protected double[][] makeCopyOfObservationsForShuffle() {

        return makeCopyOfObservationsForShuffleWeighted(normalizedWeights);
    }

    /**
     * Reset the observations for shuffle
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     */
    @Override
    protected void resetObservationsForShuffle(final double[][] copyOfObservations) {
        resetObservationsForShuffleWeighted(copyOfObservations, normalizedWeights);
    }

    /**
     * Increase the sinus(phases) and cosin(phases) arrays To avoid computing cos
     * and sin trigonometric function we use the properties : cos(a + b) = cos(a)
     * cos(b) - sin(a) sin(b) sin(a + b) = sin(a) cos(b) + cos(a) sin(b)
     */
    @Override
    protected final void updateTrigonometricNumbers() {

        updateTrigonometricNumbersWeighted(normalizedWeights);
    }
}
