package periodfinder.module.algos;

import java.util.Arrays;

import periodfinder.module.tools.UsefulFunctions;

/**
 * This class implements the conditional entropy periodogram following: Graham
 * et al 2013.
 *
 * @author Y. Damerdji
 */
final class ConditionalEntropyPeriodogramComputer extends PeriodogramComputer {

    /*
     * The overlapping phase bins (width 0.2, step 0.1) are built from the base bins
     * (width 0.1): overlapping bin iPhase = base bins (iPhase - 1) and iPhase
     */

    /* The number of points per (base phase bin, flux bin) */
    private final int[][] counts;

    private final int numberOfPhaseBins;

    private final int numberOfPhaseBinsMinusOne;

    private final int numberOfFluxBins;

    private final int numberOfFluxBinsMinusOne;

    private double currentFrequency;

    /**
     * The class constructor.
     *
     * @param inputObservationDates         : the observation dates.
     * @param inputStartFrequency           : the start frequency in the grid of
     *                                      trial frequencies.
     * @param inputStepFrequency            : the step frequency in the grid of
     *                                      trial frequencies.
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
        counts = new int[numberOfPhaseBins][numberOfFluxBins];
    }

    /**
     * Compute the periodogram value.
     *
     * @return the periodogram value.
     */
    @Override
    protected double computePeriodogramValue(final double[] standardizedObservations, final double notNeeded) {

        /* One pass over the points: count them per (base phase bin, flux bin) */
        for (int iPhase = 0; iPhase < numberOfPhaseBins; iPhase++) {
            Arrays.fill(counts[iPhase], 0);
        }

        /*
         * The phases depend only on the dates and on the frequency: compute them once
         * per frequency, not once per Monte-Carlo realisation
         */
        for (int iMes = 0; iMes < numberOfObservations; iMes++) {

            final double phase = UsefulFunctions.computeFloatingPart(observationDates[iMes] * currentFrequency);

            int phaseBin = (int) (phase * numberOfPhaseBins);
            if (phaseBin >= numberOfPhaseBins) {
                phaseBin = numberOfPhaseBinsMinusOne;
            }

            int fluxBin = (int) (standardizedObservations[iMes] * numberOfFluxBins);
            if (fluxBin >= numberOfFluxBins) {
                fluxBin = numberOfFluxBinsMinusOne;
            }

            counts[phaseBin][fluxBin]++;
        }

        double conditionalEntropy = 0.;

        for (int iPhase = 0; iPhase < numberOfPhaseBins; iPhase++) {

            /* The overlapping bin is made of the base bins (iPhase - 1) and iPhase */
            int previous = (iPhase + numberOfPhaseBinsMinusOne);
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
     * Loop over frequencies to compute the ECDF.
     */
    @Override
    protected void loopFrequenciesECDF() {

        /* The best period is the minimum of the conditional entropy */
        Arrays.fill(theECDF, Double.POSITIVE_INFINITY);

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            currentFrequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;
            makeMonteCarlo();
        }
    }

    /**
     * Loop over frequencies to compute the periodogram.
     */
    @Override
    protected void loopFrequenciesPeridogram() {

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            currentFrequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;
            periodogram[indexOfFrequency] = computePeriodogramValue(theObservations, Double.NaN);
        }
    }

    /**
     * Make the Monte-Carlo for a giver frequency.
     */
    @Override
    protected void makeMonteCarlo() {

        /* Loop over Monte-Carlo realizations */
        for (int iMC = 0; iMC < numberOfMonteCarloRealizations; iMC++) {

            final double theDistance = computePeriodogramValue(gaussianRandomNumbers[iMC], Double.NaN);

            if (theECDF[iMC] > theDistance) {
                theECDF[iMC] = theDistance;
            }
        }
    }
}
