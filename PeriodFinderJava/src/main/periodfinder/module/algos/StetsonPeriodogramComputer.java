package periodfinder.module.algos;

import java.util.Arrays;

import periodfinder.module.tools.UsefulFunctions;

/**
 * This class implements the least square periodogram following: Lafler & Kinman
 * 1965ApJS...11..216L.
 *
 * @author Y. Damerdji
 */
abstract class StetsonPeriodogramComputer extends PeriodogramComputer {

    private final class SortedPhase implements Comparable<SortedPhase> {

        /** The index of measurement */
        int indexOfMeasurement;

        /** The floating part of the phase (or phase modulo 1) */
        double normalizedPhase;

        /**
         * Compare to another phase for sorting
         *
         * @param anOtherPhase : another phase
         *
         * @return -1 if normalizedPhase is smaller than anOtherPhase.normalizedPhase, 0
         *         if equal, +1 if greater than
         */
        @Override
        public int compareTo(final SortedPhase anOtherPhase) {

            return Double.compare(normalizedPhase, anOtherPhase.normalizedPhase);
        }

        /**
         * Increase the phase by deltaPhase.
         */
        void computePhase(final int inputeIndexOfMeasurement, final double frequency) {

            indexOfMeasurement = inputeIndexOfMeasurement;
            normalizedPhase = UsefulFunctions.computeFloatingPart(observationDates[indexOfMeasurement] * frequency);
        }
    }

    /** The number of measurements minus one. */
    private final int numberOfObservationsMinusOne;

    /** The array of phases. */
    private final SortedPhase[] sortedPhases;

    private final double epsilon;

    /**
     * The class constructor.
     *
     * @param inputObservationDates         : the observation dates.
     * @param startFrequency                : the start frequency in the grid of
     *                                      trial frequencies.
     * @param stepFrequency                 : the step frequency in the grid of
     *                                      trial frequencies.
     * @param indexStartFrequency           : the index of start frequency for the
     *                                      current thread in the grid of trial
     *                                      frequencies.
     * @param inputNumberOfTrialFrequencies : the number of trial frequencies for
     *                                      the current thread.
     */
    protected StetsonPeriodogramComputer(final double[] inputObservationDates, final double inputLowestFrequency,
            final double inputStepFrequency, final int inputNumberOfShiftFrequencies,
            final int inputNumberOfTrialFrequencies) {

        /* Weights are not needed in this algorithm */
        super(inputObservationDates, inputLowestFrequency, inputStepFrequency, inputNumberOfShiftFrequencies,
                inputNumberOfTrialFrequencies);

        numberOfObservationsMinusOne = numberOfObservations - 1;
        sortedPhases = new SortedPhase[numberOfObservations];

        for (int index = 0; index < numberOfObservations; index++) {
            sortedPhases[index] = new SortedPhase();
        }

        epsilon = 1. / numberOfObservations;
    }

    /**
     * Compute the periodogram value.
     *
     * @return the periodogram value.
     */
    protected final double computePeriodogramValueUnitWeight(final double[] observations,
            final double q90Interquantile) {

        /* The last phase */
        double deltaPhase = 1. + sortedPhases[0].normalizedPhase
                - sortedPhases[numberOfObservationsMinusOne].normalizedPhase;
        double deltaObservation = observations[sortedPhases[0].indexOfMeasurement]
                - observations[sortedPhases[numberOfObservationsMinusOne].indexOfMeasurement];
        double theDistance = Math.abs(deltaObservation) / (deltaPhase + epsilon);

        int index = 0;
        while (index < numberOfObservationsMinusOne) {

            final int indexPlusOne = index + 1;
            deltaPhase = sortedPhases[indexPlusOne].normalizedPhase - sortedPhases[index].normalizedPhase;
            deltaObservation = observations[sortedPhases[indexPlusOne].indexOfMeasurement]
                    - observations[sortedPhases[index].indexOfMeasurement];
            theDistance += Math.abs(deltaObservation) / (deltaPhase + epsilon);
            index = indexPlusOne;
        }

        return theDistance / numberOfObservations / q90Interquantile;
    }

    /**
     * Compute the periodogram value.
     *
     * @return the periodogram value.
     */
    protected final double computePeriodogramValueWeighted(final double[] observations, final double[] squareErrorBars,
            final double q90Interquantile) {

        /* The last phase */
        double deltaPhase = 1. + sortedPhases[0].normalizedPhase
                - sortedPhases[numberOfObservationsMinusOne].normalizedPhase;
        double deltaObservation = observations[sortedPhases[0].indexOfMeasurement]
                - observations[sortedPhases[numberOfObservationsMinusOne].indexOfMeasurement];
        double squareSigma1 = squareErrorBars[sortedPhases[0].indexOfMeasurement];
        double squareSigma2 = squareErrorBars[sortedPhases[numberOfObservationsMinusOne].indexOfMeasurement];
        double theWeight = 1. / (squareSigma1 + squareSigma2);
        double theDistance = theWeight * Math.abs(deltaObservation) / (deltaPhase + epsilon);
        double sumOfWeights = theWeight;

        int index = 0;
        while (index < numberOfObservationsMinusOne) {

            final int indexPlusOne = index + 1;
            deltaPhase = sortedPhases[indexPlusOne].normalizedPhase - sortedPhases[index].normalizedPhase;
            deltaObservation = observations[sortedPhases[indexPlusOne].indexOfMeasurement]
                    - observations[sortedPhases[index].indexOfMeasurement];
            squareSigma1 = squareErrorBars[sortedPhases[indexPlusOne].indexOfMeasurement];
            squareSigma2 = squareErrorBars[sortedPhases[index].indexOfMeasurement];
            theWeight = 1. / (squareSigma1 + squareSigma2);
            theDistance += theWeight * Math.abs(deltaObservation) / (deltaPhase + epsilon);
            sumOfWeights += theWeight;
            index = indexPlusOne;
        }

        return theDistance / sumOfWeights / q90Interquantile;
    }

    /**
     * Loop over frequencies to compute the ECDF.
     */
    @Override
    protected void loopFrequenciesECDF() {

        Arrays.fill(theECDF, Double.POSITIVE_INFINITY);

        /* Loop over frequencies */
        for (int indexOfFrequency = 0; indexOfFrequency < numberOfTrialFrequencies; indexOfFrequency++) {

            final double frequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;

            /* Compute and sort phases */
            for (int index = 0; index < numberOfObservations; index++) {
                sortedPhases[index].computePhase(index, frequency);
            }

            Arrays.sort(sortedPhases);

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

            final double frequency = lowestFrequency + (indexOfFrequency + numberOfShiftFrequencies) * stepFrequency;

            /* Compute and sort phases */
            for (int index = 0; index < numberOfObservations; index++) {
                sortedPhases[index].computePhase(index, frequency);
            }

            Arrays.sort(sortedPhases);

            periodogram[indexOfFrequency] = computePeriodogramValue(theObservations, theObservationsStatistics);
        }
    }

    /**
     * Make the Monte-Carlo for a giver frequency.
     */
    @Override
    protected void makeMonteCarlo() {

        /* Loop over Monte-Carlo realizations */
        for (int iMC = 0; iMC < numberOfMonteCarloRealizations; iMC++) {

            final double theDistanceNormalized = computePeriodogramValue(gaussianRandomNumbers[iMC],
                    randomNumbersStatistics[iMC]);

            if (theECDF[iMC] > theDistanceNormalized) {
                // System.out.println(allCPUsHighestPeaks[indexOfCPU][0]);
                theECDF[iMC] = theDistanceNormalized;
            }
        }
    }
}
