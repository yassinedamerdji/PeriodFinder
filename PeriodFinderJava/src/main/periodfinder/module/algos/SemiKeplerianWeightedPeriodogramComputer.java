package periodfinder.module.algos;

import java.util.Arrays;

import periodfinder.module.containers.TrigonometricNumber;
import periodfinder.module.kepler.PrecomputedTrueAnomalies;
import periodfinder.module.tools.UsefulFunctions;

/**
 * This class implements the semi Keplerian peridogram.
 *
 * Damerdji et al. 2027 (https://arxiv.org/pdf/2612.07386)
 *
 * @author Y. Damerdji
 */
final class SemiKeplerianWeightedPeriodogramComputer extends FixedFourierSeriesWeightedPeridodogramComputer {

    /** The largest allowed approached eccentricity. */
    private static final double MAXIMUM_ALLOWED_ECCENTRICITY = 0.95;

    /** The bad peridogram value. */
    private static final double BAD_PERIDOGRAM_VALUE = Double.NaN;

    /** The precomputed track table of cosine and sine of true anomalies. */
    private final PrecomputedTrueAnomalies theKeplerTables;

    /** The cosinus and sinus delta phases */
    private final TrigonometricNumber cosinSinusTrueAnomaly;

    private final double localDoF;

    /**
     * The class constructor.
     *
     * @param inputObservationDates         : The observation dates.
     * @param inputNormalizedWeights:       The observation normalized weights.
     * @param inputKeplerTables             : The track table of cosine and sine of
     *                                      true anomalies.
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
    protected SemiKeplerianWeightedPeriodogramComputer(final double[] inputObservationDates,
            final double[] inputNormalizedWeights, final PrecomputedTrueAnomalies inputKeplerTables,
            final double inputLowestFrequency, final double inputStepFrequency, final int inputNumberOfShiftFrequencies,
            final int inputNumberOfTrialFrequencies, final int inputResetCosinSineEvery) {

        super(2, inputObservationDates, inputNormalizedWeights, inputLowestFrequency, inputStepFrequency,
                inputNumberOfShiftFrequencies, inputNumberOfTrialFrequencies, inputResetCosinSineEvery);
        theKeplerTables = inputKeplerTables;
        cosinSinusTrueAnomaly = new TrigonometricNumber();
        localDoF = (numberOfObservations - 5) / 4.;
    }

    /**
     * Compute the periodogram value.
     *
     * @return fisher : the periodogram value.
     */
    @Override
    protected double computePeriodogramValue(final double[] meanSubtractedObservations, final double theVariance) {

        super.computePeriodogramValue(meanSubtractedObservations, theVariance);

        final double a1 = getCoefficient(INDEX_COS1);
        final double b1 = getCoefficient(INDEX_SIN1);
        final double a2 = getCoefficient(INDEX_COS2);
        final double b2 = getCoefficient(INDEX_SIN2);

        /* The ratio of amplitudes */
        final double approachedEccentricity = Math.sqrt((a2 * a2 + b2 * b2) / (a1 * a1 + b1 * b1));
        /* We do not process eccentricities out of range */
        if (approachedEccentricity >= MAXIMUM_ALLOWED_ECCENTRICITY) {
            return BAD_PERIDOGRAM_VALUE;
        }

        /*
         * The phase difference : Math.atan2(-b1, a1) - Math.atan2(-b2, a2) =
         * Math.atan2(b2 * a1 - b1 * a2, a1 * a2 + b1 * b2)
         */
        final double deltaPhase = Math.atan2(b2 * a1 - b1 * a2, a1 * a2 + b1 * b2);

        final double approachedTimeOfPeriastron = deltaPhase / UsefulFunctions.TWO_PI / currentFrequency;

        double meanCos = 0.;
        double meanSin = 0.;
        double varianceCos = 0.;
        double varianceSin = 0.;
        double covarianceCosSin = 0.;
        double covarianceCosY = 0.;
        double covarianceSinY = 0.;

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            theKeplerTables.computeCosinAndSinusTrueAnomaly(observationDates[iMes], currentFrequency,
                    approachedTimeOfPeriastron, approachedEccentricity, cosinSinusTrueAnomaly);

            final double weightedCos = normalizedWeights[iMes] * cosinSinusTrueAnomaly.getCosin();
            final double weightedSin = normalizedWeights[iMes] * cosinSinusTrueAnomaly.getSinus();
            meanCos += weightedCos;
            meanSin += weightedSin;
            varianceCos += weightedCos * cosinSinusTrueAnomaly.getCosin();
            varianceSin += weightedSin * cosinSinusTrueAnomaly.getSinus();
            covarianceCosSin += weightedCos * cosinSinusTrueAnomaly.getSinus();
            covarianceCosY += weightedCos * meanSubtractedObservations[iMes];
            covarianceSinY += weightedSin * meanSubtractedObservations[iMes];
        }

        varianceCos -= meanCos * meanCos;
        varianceSin -= meanSin * meanSin;
        covarianceCosSin -= meanCos * meanSin;
        // meanSubtractedObservations : mean = 0
        // covarianceCosY -= meanCos * meanAndVariance.getMean();
        // covarianceSinY -= meanSin * meanAndVariance.getMean();
        final double determinant = varianceCos * varianceSin - covarianceCosSin * covarianceCosSin;
        final double amplitudeCos = (varianceSin * covarianceCosY - covarianceCosSin * covarianceSinY) / determinant;
        final double amplitudeSin = (varianceCos * covarianceSinY - covarianceCosSin * covarianceCosY) / determinant;

        final double spectrumValue = amplitudeCos * covarianceCosY + amplitudeSin * covarianceSinY;

        return spectrumValue * localDoF / (theVariance - spectrumValue);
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
}
