package periodfinder.module.algos;

import java.util.Arrays;

import periodfinder.module.tools.UsefulFunctions;

/**
 * This class implements the conditional entropy periodogram following:
 *
 * Graham 2013MNRAS.434.3423G.
 *
 * @author R. Djouadi /Y. Damerdji
 */
final class ConditionalEntropyPeriodogramComputer extends PeriodogramComputer {

    /** The matrix of counts */
    private final int[][] counts;

    /** The number of phases bins */
    private final int numberOfPhaseBins;

    /** numberOfBins - 1 */
    private final int numberOfPhaseBinsMinusOne;

    /** The number of flux bins */
    private final int numberOfFluxBins;

    /** numberOfFluxBins - 1 */
    private final int numberOfFluxBinsMinusOne;

    /** The index of phase bins */
    private final int[] indexOfPhaseBins;

    /** The index of flux bins */
    private final int[] indexOfFluxBins;

    /**
     * The class constructor.
     *
     * @param inputNumberOfPhaseBins        : The number of phases bins
     * @param inputNumberOfFluxBins         : The number of flux bins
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
    protected ConditionalEntropyPeriodogramComputer(final int inputNumberOfPhaseBins, final int inputNumberOfFluxBins,
            final double[] inputObservationDates, final double inputStartFrequency, final double inputStepFrequency,
            final int inputNumberOfShiftFrequencies, final int inputNumberOfTrialFrequencies) {

        /* Weights are not needed in this algorithm */
        super(inputObservationDates, inputStartFrequency, inputStepFrequency, inputNumberOfShiftFrequencies,
                inputNumberOfTrialFrequencies);

        numberOfPhaseBins = inputNumberOfPhaseBins;
        numberOfPhaseBinsMinusOne = numberOfPhaseBins - 1;
        numberOfFluxBins = inputNumberOfFluxBins;
        numberOfFluxBinsMinusOne = numberOfFluxBins - 1;
        indexOfPhaseBins = new int[numberOfObservations];
        indexOfFluxBins = new int[numberOfObservations];
        counts = new int[numberOfPhaseBins][numberOfFluxBins];
    }

    /**
     * Compute the periodogram value. Unit weighting scheme.
     *
     *
     * @return the periodogram value.
     */
    @Override
    protected double computeNoisePeriodogramValue(final int indexOfRealization) {
        return computePeriodogram();
    }

    /**
     * Compute the periodogram value. Unit weighting scheme.
     *
     *
     * @return the periodogram value.
     */
    @Override
    protected double computeObservationPeriodogramValue() {
        return computePeriodogram();
    }

    /**
     * Compute the periodogram value. Unit weighting scheme.
     *
     * @return the periodogram value.
     */
    private double computePeriodogram() {

        /* One pass over the points: count them per (base phase bin, flux bin) */
        for (int iPhase = 0; iPhase < numberOfPhaseBins; iPhase++) {
            Arrays.fill(counts[iPhase], 0);
        }

        /*
         * The phases depend only on the dates and on the frequency: compute them once
         * per frequency, not once per Monte-Carlo realisation
         */
        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            final int phaseBin = indexOfPhaseBins[iMes];
            final int fluxBin = indexOfFluxBins[iMes];
            counts[phaseBin][fluxBin]++;
        }

        double conditionalEntropy = 0.;

        for (int iPhase = 0; iPhase < numberOfPhaseBins; iPhase++) {

            /* The overlapping bin is made of the base bins (iPhase - 1) and iPhase */
            int previous = iPhase + numberOfPhaseBinsMinusOne;
            if (previous >= numberOfPhaseBins) {
                previous -= numberOfPhaseBins;
            }

            int nj = 0;
            for (int iFlux = 0; iFlux < numberOfFluxBins; iFlux++) {
                nj += counts[iPhase][iFlux] + counts[previous][iFlux];
            }

            if (nj == 0) {
                continue;
            }

            /* p(phi_j) marginal prob */
            final double pPhi = (double) nj / numberOfObservations;

            for (int iFlux = 0; iFlux < numberOfFluxBins; iFlux++) {

                final int nij = counts[iPhase][iFlux] + counts[previous][iFlux];
                if (nij == 0) {
                    continue;
                }

                /* p(m,phi) joint proba */
                final double pij = (double) nij / numberOfObservations;

                /* Hc = p(m,phi) * log( p(phi) / p(m,phi) ) */
                conditionalEntropy += pij * Math.log(pPhi / pij);
            }
        }

        return conditionalEntropy;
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
    private void fillIndexOfFluxBins(final double[] standardizedObservations) {

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            indexOfFluxBins[iMes] = (int) (standardizedObservations[iMes] * numberOfFluxBins);
            if (indexOfFluxBins[iMes] >= numberOfFluxBins) {
                indexOfFluxBins[iMes] = numberOfFluxBinsMinusOne;
            }
        }
    }

    /**
     * Fill the index of bins.
     */
    private void fillIndexOfPhaseBins() {

        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            final double phase = UsefulFunctions.computeFloatingPart(observationDates[iMes] * currentFrequency);
            indexOfPhaseBins[iMes] = (int) (phase * numberOfPhaseBins);

            /*
             * Not needed : if (indexOfPhaseBins[iMes] == numberOfPhaseBins) {
             * indexOfPhaseBins[iMes] = numberOfPhaseBinsMinusOne; }
             */
        }
    }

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

        /* Fill the index of bins of flux once */
        fillIndexOfFluxBins(theObservations);

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            currentFrequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;
            fillIndexOfPhaseBins();
            periodogram[indexOfFrequency] = computeObservationPeriodogramValue();
        }
    }

    /**
     * Loop over frequencies to compute shuffling data ECDF.
     */
    @Override
    protected void loopFrequenciesShuffleECDF() {

        /* The best period is the minimum of the conditional entropy */
        Arrays.fill(theECDF, Double.POSITIVE_INFINITY);

        /* Create a copy of the observation */
        final double[][] copyOfObservations = makeCopyOfObservationsForShuffle();

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            currentFrequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;
            fillIndexOfPhaseBins();

            /* Loop over shuffling steps */
            int iMC = 0;
            while (iMC < numberOfMonteCarloRealizations) {

                /* Do a complete rotation of the observations */
                final int iMCPlusOne = iMC + 1;
                doObservationShuffle(copyOfObservations, iMCPlusOne);

                /* Fill the index of bins of flux once */
                fillIndexOfFluxBins(theObservations);

                final double theDistance = computeObservationPeriodogramValue();

                if (theECDF[iMC] > theDistance) {
                    theECDF[iMC] = theDistance;
                }

                iMC = iMCPlusOne;
            }
        }

        /* Reset the observations to their original state */
        resetObservationsForShuffle(copyOfObservations);
    }

    /**
     * Loop over frequencies to compute the ECDF.
     */
    @Override
    protected void loopFrequenciesWhiteNoiseECDF() {

        /* The best period is the minimum of the conditional entropy */
        Arrays.fill(theECDF, Double.POSITIVE_INFINITY);

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            currentFrequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;
            // Fill the index of bins once for all noise realizations.
            fillIndexOfPhaseBins();
            makeMonteCarlo();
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
     * Make the Monte-Carlo for a giver frequency.
     */
    @Override
    protected void makeMonteCarlo() {

        /* Loop over Monte-Carlo realizations */
        for (int iMC = 0; iMC < numberOfMonteCarloRealizations; iMC++) {

            fillIndexOfFluxBins(gaussianRandomNumbers[iMC]);
            final double theDistance = computeNoisePeriodogramValue(iMC);

            if (theECDF[iMC] > theDistance) {
                theECDF[iMC] = theDistance;
            }
        }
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
