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

        weights = inputWeights;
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
     * Fill the index of bins.
     */
    @Override
    protected void fillIndexOfBins() {

        /* Reset to zero */
        Arrays.fill(sumOfWeightsPerBin, 0.);

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            final double phase = UsefulFunctions.computeFloatingPart(observationDates[iMes] * currentFrequency);
            int iBin = (int) (phase * numberOfBins);

            if (iBin == numberOfBins) {
                iBin = numberOfBinsMinusOne;
            }

            indexOfPhaseBins[iMes] = iBin;
            sumOfWeightsPerBin[iBin] += weights[iMes];
        }
    }
}
