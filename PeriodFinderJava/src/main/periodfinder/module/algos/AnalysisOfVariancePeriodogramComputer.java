package periodfinder.module.algos;

import java.util.Arrays;

/**
 * This class implements the Analysis of Variance periodogram following:
 *
 * Schwarzenberg-Czerny 1989MNRAS.241..153S.
 *
 * @author Y. Damerdji
 */
abstract class AnalysisOfVariancePeriodogramComputer extends PeriodogramComputer {

    /** The number of phases bins. */
    protected final int numberOfBins;

    /** numberOfBins - 1 */
    protected final int numberOfBinsMinusOne;

    /** numberOfObservations - numberOfBins */
    private final int nMinusNumberOfBins;

    /** The index of phase bins */
    protected final int[] indexOfPhaseBins;

    /** The sum of weights per bin */
    protected final double[] sumOfWeightsPerBin;

    /** The mean of observations in every bin */
    private final double[] meanOfObservationsInBin;

    /** The square of observations in every bin */
    private final double[] sumOfSquareObservationsInBin;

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
    protected AnalysisOfVariancePeriodogramComputer(final int inputNumberOfBins, final double[] inputObservationDates,
            final double inputLowestFrequency, final double inputStepFrequency, final int inputNumberOfShiftFrequencies,
            final int inputNumberOfTrialFrequencies) {

        /* Weights are not needed in this algorithm */
        super(inputObservationDates, inputLowestFrequency, inputStepFrequency, inputNumberOfShiftFrequencies,
                inputNumberOfTrialFrequencies);

        numberOfBins = inputNumberOfBins;
        numberOfBinsMinusOne = numberOfBins - 1;
        nMinusNumberOfBins = numberOfObservations - numberOfBins;
        indexOfPhaseBins = new int[numberOfObservations];
        meanOfObservationsInBin = new double[numberOfBins];
        sumOfSquareObservationsInBin = new double[numberOfBins];
        sumOfWeightsPerBin = new double[numberOfBins];
    }

    /**
     * Compute the periodogram value. Unit weighting scheme.
     *
     * @param meanSubtractedObservations : the mean subtracted observations.
     *
     * @return the periodogram value.
     */
    protected double computePeriodogramValueUnitWeight(final double[] meanSubtractedObservations) {

        /* Reset to zero */
        Arrays.fill(meanOfObservationsInBin, 0.);
        Arrays.fill(sumOfSquareObservationsInBin, 0.);

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            final int iBin = indexOfPhaseBins[iMes];
            meanOfObservationsInBin[iBin] += meanSubtractedObservations[iMes];
            sumOfSquareObservationsInBin[iBin] += meanSubtractedObservations[iMes] * meanSubtractedObservations[iMes];
        }

        double squareS1 = 0.;
        double squareS2 = 0.;

        for (int iBin = 0; iBin < numberOfBins; iBin++) {

            if (sumOfWeightsPerBin[iBin] > 0.) {
                meanOfObservationsInBin[iBin] /= sumOfWeightsPerBin[iBin];
                sumOfSquareObservationsInBin[iBin] -= sumOfWeightsPerBin[iBin] * meanOfObservationsInBin[iBin]
                        * meanOfObservationsInBin[iBin];

                // meanSubtractedObservations : mean = 0
                final double deltaMean = meanOfObservationsInBin[iBin];
                squareS1 += sumOfWeightsPerBin[iBin] * deltaMean * deltaMean;
                squareS2 += sumOfSquareObservationsInBin[iBin];
            }
        }

        squareS1 /= numberOfBinsMinusOne;
        squareS2 /= nMinusNumberOfBins;

        return squareS1 / squareS2;
    }

    /**
     * Compute the periodogram value. Error bar weighting scheme.
     *
     * @param weights                    : the statistical weights.
     * @param meanSubtractedObservations : the mean subtracted observations.
     *
     * @return the periodogram value.
     */
    protected double computePeriodogramValueWeighted(final double[] weights,
            final double[] meanSubtractedObservations) {

        /* Reset to zero */
        Arrays.fill(meanOfObservationsInBin, 0.);
        Arrays.fill(sumOfSquareObservationsInBin, 0.);

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            final int iBin = indexOfPhaseBins[iMes];
            meanOfObservationsInBin[iBin] += weights[iMes] * meanSubtractedObservations[iMes];
            sumOfSquareObservationsInBin[iBin] += weights[iMes] * meanSubtractedObservations[iMes]
                    * meanSubtractedObservations[iMes];
        }

        double squareS1 = 0.;
        double squareS2 = 0.;

        for (int iBin = 0; iBin < numberOfBins; iBin++) {

            if (sumOfWeightsPerBin[iBin] > 0.) {
                meanOfObservationsInBin[iBin] /= sumOfWeightsPerBin[iBin];
                sumOfSquareObservationsInBin[iBin] -= sumOfWeightsPerBin[iBin] * meanOfObservationsInBin[iBin]
                        * meanOfObservationsInBin[iBin];

                // meanSubtractedObservations : mean = 0
                final double deltaMean = meanOfObservationsInBin[iBin];
                squareS1 += sumOfWeightsPerBin[iBin] * deltaMean * deltaMean;

                squareS2 += sumOfSquareObservationsInBin[iBin];
            }
        }

        squareS1 /= numberOfBinsMinusOne;
        squareS2 /= nMinusNumberOfBins;

        return squareS1 / squareS2;
    }

    /**
     * Fill the index of bins.
     */
    protected abstract void fillIndexOfBins();

    /**
     * Fill the statistics related to the observations
     */
    @Override
    protected void fillObservationStatistics() {
        // Nothing to do here
    }

    /**
     * Fill the statistics related to Ggaussian numbers
     */
    @Override
    protected void fillRandomNumbersStatistics() {
        // Nothing to do here
    }

    /**
     * Loop over frequencies to compute the periodogram.
     */
    @Override
    protected void loopFrequenciesPeridogram() {

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            currentFrequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;
            fillIndexOfBins();
            periodogram[indexOfFrequency] = computeObservationPeriodogramValue();
        }
    }

    /**
     * Loop over frequencies to compute shuffling data ECDF.
     */
    @Override
    protected void loopFrequenciesShuffleECDF() {

        Arrays.fill(theECDF, 0.);

        /* Create a copy of the observation */
        final double[] copyOfObservations = new double[theObservations.length];
        System.arraycopy(theObservations, 0, copyOfObservations, 0, theObservations.length);

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            currentFrequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;
            fillIndexOfBins();

            /* Loop over shuffling steps */
            int iMC = 0;
            while (iMC < numberOfMonteCarloRealizations) {

                final int iMCPlusOne = iMC + 1;
                final int numberOfCopied = theObservations.length - iMCPlusOne;

                /* Do a complete rotation of the observations */
                System.arraycopy(copyOfObservations, iMCPlusOne, theObservations, 0, numberOfCopied);
                System.arraycopy(copyOfObservations, 0, theObservations, numberOfCopied, iMCPlusOne);

                final double theDistance = computeObservationPeriodogramValue();

                if (theECDF[iMC] < theDistance) {
                    theECDF[iMC] = theDistance;
                }

                iMC = iMCPlusOne;
            }
        }

        /* Reset the observations to their original state */
        System.arraycopy(copyOfObservations, 0, theObservations, 0, theObservations.length);
    }

    /**
     * Loop over frequencies to compute the ECDF.
     */
    @Override
    protected void loopFrequenciesWhiteNoiseECDF() {

        Arrays.fill(theECDF, 0.);

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            currentFrequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;
            // Fill the index of bins once for all noise realizations.
            fillIndexOfBins();
            makeMonteCarlo();
        }
    }

    /**
     * Make the Monte-Carlo for a giver frequency.
     */
    @Override
    protected void makeMonteCarlo() {

        /* Loop over Monte-Carlo realizations */
        for (int iMC = 0; iMC < numberOfMonteCarloRealizations; iMC++) {

            final double theDistance = computeNoisePeriodogramValue(iMC);

            if (theECDF[iMC] < theDistance) {
                theECDF[iMC] = theDistance;
            }
        }
    }
}
