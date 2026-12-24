package periodfinder.module.algos;

import java.util.Arrays;

import periodfinder.module.tools.UsefulFunctions;

/**
 * This class implements the Analysis of Variance periodogram following:
 *
 * Schwarzenberg-Czerny 1989MNRAS.241..153S. This is a subclass in which we
 * apply a weighting by error bars scheme.
 *
 *
 * @author Y. Damerdji
 */
final class AnalysisOfVarianceWeightedPeriodogramComputer extends AnalysisOfVariancePeriodogramComputer {

    /** The statistical weights. */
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

        /* Need to clone it because the shuffle ECDFs in multi-thread will modify it. */
        weights = inputWeights.clone();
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

        return computePeriodogramValueWeighted(weights, gaussianRandomNumbers[indexOfRealization]);
    }

    /**
     * Compute the periodogram value.
     *
     * @return the periodogram value of the observations.
     */
    @Override
    protected double computeObservationPeriodogramValue() {

        return computePeriodogramValueWeighted(weights, theObservations);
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

        doObservationShuffleWeighted(copyOfObservations, weights, indexShift);
    }

    /**
     * Fill the index of bins.
     */
    @Override
    protected void fillIndexOfBins() {

        /* Reset to zero */
        Arrays.fill(sumOfWeightsPerBin, 0.);

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            final double phase = UsefulFunctions.computeFloatingPart(observationDates[iMes] * currentFrequency);
            final int iBin = (int) (phase * numberOfBins);

            /*
             * No needed : computeFloatingPart is such that the result is smaller than units
             * if (iBin == numberOfBins) { iBin = numberOfBinsMinusOne; }
             */

            indexOfPhaseBins[iMes] = iBin;
            sumOfWeightsPerBin[iBin] += weights[iMes];
        }
    }

    /**
     * Loop over frequencies to compute shuffling data ECDF.
     */
    @Override
    protected void loopFrequenciesShuffleECDF() {

        Arrays.fill(theECDF, 0.);

        /* Create a copy of the observation */
        final double[][] copyOfObservations = makeCopyOfObservationsForShuffle();

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            currentFrequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;

            /* Loop over shuffling steps */
            int iMC = 0;
            while (iMC < numberOfMonteCarloRealizations) {

                /* Do a complete rotation of the observations */
                final int iMCPlusOne = iMC + 1;
                doObservationShuffle(copyOfObservations, iMCPlusOne);
                // Must refill the bins because the weights have changed
                fillIndexOfBins();

                final double theDistance = computeObservationPeriodogramValue();

                if (theECDF[iMC] < theDistance) {
                    theECDF[iMC] = theDistance;
                }

                iMC = iMCPlusOne;
            }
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

        return makeCopyOfObservationsForShuffleWeighted(weights);
    }

    /**
     * Reset the observations for shuffle
     *
     * @param copyOfObservations : a copy of the observations (and the weights if
     *                           the computation is weighted).
     */
    @Override
    protected void resetObservationsForShuffle(final double[][] copyOfObservations) {
        resetObservationsForShuffleWeighted(copyOfObservations, weights);
    }
}
