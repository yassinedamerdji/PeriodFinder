package periodfinder.module.tools;

import org.apache.commons.numbers.gamma.RegularizedBeta;

/**
 * In this class, we create static methods useful for the used algorithms in the
 * project.
 *
 * @author Y.Damerdji
 */
public final class UsefulFunctions {

    /**
     * The smallest double number different than 1.
     */
    public static final double EPSILON = Math.ulp(1.);

    /** 2 * Math.PI */
    public static final double TWO_PI = 2 * Math.PI;

    /**
     * Compute the floating part of a double value Casting to long is faster than
     * Math.floor
     *
     * @param doubleValue : The input double value
     *
     * @return floatingPart : The floating part of the input double value
     */
    public static double computeFloatingPart(final double doubleValue) {

        /* Cast to long is faster than math.floor */
        double floatingPart = doubleValue - (long) doubleValue;
        if (floatingPart < 0.) {
            floatingPart += 1.;
        }

        return floatingPart;
    }

//    /**
//     * Find the greatest common divisor of 2 real positive numbers L,S (L > S) using
//     * Euclide's scheme.
//     *
//     * @param x : 1st real number.
//     * @param y : 2nd real number.
//     *
//     * @return the greatest common divisor of x and y.
//     **/
//    public static double computeGCD(final double x, final double y) {
//
//        if (!Double.isFinite(x) || !Double.isFinite(y) || (x <= 0.) || (y <= 0.)) {
//            /* We return NaN instead of 0 to stop the iterations */
//            return Double.NaN;
//        }
//
//        double largest = x;
//        double smallest = y;
//
//        if (y > x) {
//
//            largest = y;
//            smallest = x;
//        }
//
//        while (smallest > EPSILON) {
//
//            /*
//             * The cast to long is justified because we stop at epsilon = 2.22e-16, 1 /
//             * (2^63 - 1) = 1e-17
//             */
//            final long theQuotient = (long) (largest / smallest);
//            final double theRest = largest - theQuotient * smallest;
//
//            if (theRest > EPSILON) {
//
//                largest = smallest;
//                smallest = theRest;
//
//            } else {
//
//                return smallest;
//            }
//        }
//
//        /*
//         * We reached epsilon without having converged, we are not able to determine GCD
//         */
//        return Double.NaN;
//    }

    /**
     * Find the greatest common divisor of 2 real positive numbers L,S (L > S) using
     * Euclide's scheme :
     *
     * R_1 = L - long(L / S) S = L - i_1 S R_2 = S - long(S / R_1) R_1 = S - i_2 R_1
     * R_3 = R_1 - long(R_1 / R_2) R_2 = R_1 - i_3 R_2 R_q = R_{q - 2} - i_q R_{q-1}
     *
     * To avoid propagating round-off errors on R_q, we rewrite R_q as :
     *
     * R_q = V_q [L,S]' = [V_{q - 2} - i_q V_{q-1}] [L,S]'
     *
     * With initial vectors for L and S: V_{-1} = [1,0] V_{0} = [0,1]
     *
     * @param x : 1st real number.
     * @param y : 2nd real number.
     *
     * @return the greatest common divisor of x and y.
     **/
    public static double computeGCD(final double x, final double y) {

        if ((x <= 0.) || (y <= 0.)) {
            return Double.NaN;
        }

        double largest = x;
        double smallest = y;

        if (y > x) {

            largest = y;
            smallest = x;
        }

        final double originalLargest = largest;
        final double originalSmallest = smallest;

        long arrayMinusTwo1 = 1L;
        long arrayMinusTwo2 = 0L;
        long arrayMinusOne1 = 0L;
        long arrayMinusOne2 = 1L;

        while (smallest > EPSILON) {

            final long theQuotient = (long) (largest / smallest);
            final long arrayCurrent1 = arrayMinusTwo1 - theQuotient * arrayMinusOne1;
            final long arrayCurrent2 = arrayMinusTwo2 - theQuotient * arrayMinusOne2;
            final double theRest = arrayCurrent1 * originalLargest + arrayCurrent2 * originalSmallest;

            if (theRest > EPSILON) {

                largest = smallest;
                smallest = theRest;
                arrayMinusTwo1 = arrayMinusOne1;
                arrayMinusTwo2 = arrayMinusOne2;
                arrayMinusOne1 = arrayCurrent1;
                arrayMinusOne2 = arrayCurrent2;

            } else {

                return smallest;
            }
        }

        return largest;
    }

    /**
     * Compute a normalized phase (normalized == [0,1[)
     *
     * @param observationDate : the observation date
     * @param frequency       : the frequency
     *
     * @return the normalized phase
     */
    public static double computeNormalisedPhaseWithFrequency(final double observationDate, final double frequency) {

        return computeFloatingPart(observationDate * frequency);
    }

    /**
     * Compute a normalized phase (normalized == [0,1[)
     *
     * @param observationDate : the observation date
     * @param period          : the period
     *
     * @return phase : the normalized phase
     */
    public static double computeNormalisedPhaseWithPeriod(final double observationDate, final double period) {

        return computeFloatingPart(observationDate / period);
    }

    /**
     * Fisher-Snedecor test to check if the added parameter is significant : nested
     * models.
     *
     * @param oldChiSquare       : The unnormalized chiSquare of the. previous fit.
     * @param newChiSquare       : The unnormalized chiSquare of the current fit.
     * @param oldDegreeOfFreedom : The degree of freedom of the previous fit.
     * @param newDegreeOfFreedom : The degree of freedom of the current fit.
     *
     * @return theProbability : The probability of the new fit to be significantly
     *         better than the previous one.
     */
    public static double computeProbabilityOfNestedModels(final double oldChiSquare, final double newChiSquare,
            final int oldDegreeOfFreedom, final int newDegreeOfFreedom) {

        if (newChiSquare >= oldChiSquare) {
            return 0.;
        }

        final int deltaDegreeOfFreedom = oldDegreeOfFreedom - newDegreeOfFreedom;
        final double testFisher = (oldChiSquare - newChiSquare) * newDegreeOfFreedom / newChiSquare
                / deltaDegreeOfFreedom;
        final double betaIncompleteFactor = 1. / (1. + newDegreeOfFreedom / (deltaDegreeOfFreedom * testFisher));

        double theProbability = RegularizedBeta.value(betaIncompleteFactor, deltaDegreeOfFreedom / 2.,
                newDegreeOfFreedom / 2.);

        if (Double.isNaN(theProbability)) {
            theProbability = 0.;
        }

        return theProbability;
    }

    /**
     * Compute an unnormalized phase (unnormalized == [0,2 * Math.PI[)
     *
     * @param observationDate : the observation date
     * @param frequency       : the frequency
     *
     * @return the unnormalized phase
     */
    public static double computeUnnormalisedPhaseWithFrequency(final double observationDate, final double frequency) {

        return TWO_PI * computeNormalisedPhaseWithFrequency(observationDate, frequency);
    }

    /**
     * Compute an unnormalized phase (unnormalized == [0,2 * Math.PI[)
     *
     * @param observationDate : the observation date
     * @param period          : the period
     *
     * @return the unnormalized phase
     */
    public static double computeUnnormalisedPhaseWithPeriod(final double observationDate, final double period) {

        return TWO_PI * computeNormalisedPhaseWithPeriod(observationDate, period);
    }

    /**
     * Class constructor
     */
    private UsefulFunctions() {
    }
}
