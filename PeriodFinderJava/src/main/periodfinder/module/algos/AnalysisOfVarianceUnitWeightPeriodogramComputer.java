package periodfinder.module.algos;

import java.util.Arrays;

import periodfinder.module.tools.UsefulFunctions;

/**
 * This class implements the Analysis of Variance periodogram following:
 *
 * Schwarzenberg-Czerny 1989MNRAS.241..153S. This is a subclass in which we
 * apply a unit weighting scheme.
 *
 *
 * @author Y. Damerdji
 */
final class AnalysisOfVarianceUnitWeightPeriodogramComputer extends AnalysisOfVariancePeriodogramComputer {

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
    protected AnalysisOfVarianceUnitWeightPeriodogramComputer(final int inputNumberOfBins,
            final double[] inputObservationDates, final double inputLowestFrequency, final double inputStepFrequency,
            final int inputNumberOfShiftFrequencies, final int inputNumberOfTrialFrequencies) {

        /* Weights are not needed in this algorithm */
        super(inputNumberOfBins, inputObservationDates, inputLowestFrequency, inputStepFrequency,
                inputNumberOfShiftFrequencies, inputNumberOfTrialFrequencies);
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

        return computePeriodogramValueUnitWeight(gaussianRandomNumbers[indexOfRealization]);
    }

    /**
     * Compute the periodogram value.
     *
     * @return the periodogram value of the observations.
     */
    @Override
    protected double computeObservationPeriodogramValue() {

        return computePeriodogramValueUnitWeight(theObservations);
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
             * No needed : computeFloatingPart if (iBin == numberOfBins) { iBin =
             * numberOfBinsMinusOne; }
             */

            indexOfPhaseBins[iMes] = iBin;
            sumOfWeightsPerBin[iBin] += 1;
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
            fillIndexOfBins();

            /* Loop over shuffling steps */
            int iMC = 0;
            while (iMC < numberOfMonteCarloRealizations) {

                /* Do a complete rotation of the observations */
                final int iMCPlusOne = iMC + 1;
                doObservationShuffle(copyOfObservations, iMCPlusOne);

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
}
