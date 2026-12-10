package periodfinder.module.containers;

import java.util.Arrays;

/**
 * Compute the weighted mean and variance of an aarray of observations.
 *
 * @author Y. Damerdji
 *
 */
public class ObservationStatistics {

    /**
     * The class constructor.
     *
     * @param observations : the observations.
     */
    public static double computeQ90(final double[] observations) {

        final double[] newArray = new double[observations.length];
        System.arraycopy(observations, 0, newArray, 0, observations.length);
        Arrays.sort(newArray);

        final int nMinusOne = observations.length - 1;
        final int index05 = (int) Math.round(nMinusOne * 0.05);
        final int index95 = (int) Math.round(nMinusOne * 0.95);

        double theMin = observations[0];
        double theMax = observations[0];

        for (int index = 1; index < observations.length; index++) {

            if (theMin > observations[index]) {
                theMin = observations[index];
            } else if (theMax < observations[index]) {
                theMax = observations[index];
            }
        }

        return newArray[index95] - newArray[index05];
    }

    /**
     * The class constructor.
     *
     * @param weights      : The observation weights.
     * @param observations : the observations.
     */
    public static double computeVariance(final double[] meanSubtractedObservations) {

        double variance = 0.;

        for (int index = 0; index < meanSubtractedObservations.length; index++) {
            variance += meanSubtractedObservations[index] * meanSubtractedObservations[index];
        }

        variance /= meanSubtractedObservations.length;

        return variance;
    }

    /**
     * The class constructor.
     *
     * @param weights      : The observation weights.
     * @param observations : the observations.
     */
    public static double computeVariance(final double[] normalizedWeights, final double[] meanSubtractedObservations) {

        double variance = 0.;

        for (int index = 0; index < meanSubtractedObservations.length; index++) {
            variance += normalizedWeights[index] * meanSubtractedObservations[index]
                    * meanSubtractedObservations[index];
        }

        return variance;
    }

    /**
     * The class constructor.
     *
     * @param weights      : The observation weights.
     * @param observations : the observations.
     */
    public static double[] standardize(final double[] observations) {

        double theMin = observations[0];
        double theMax = observations[0];

        for (int index = 1; index < observations.length; index++) {
            if (theMin > observations[index]) {
                theMin = observations[index];
            }
            if (theMax < observations[index]) {
                theMax = observations[index];
            }
        }

        double theRange = theMax - theMin;
        if (theRange == 0.) {
            theRange = 1.;
        }

        final double[] standirdizeObservations = new double[observations.length];

        for (int index = 0; index < observations.length; index++) {
            standirdizeObservations[index] = (observations[index] - theMin) / theRange;
        }

        return standirdizeObservations;
    }

    /**
     * The class constructor.
     *
     * @param weights      : The observation weights.
     * @param observations : the observations.
     */
    public static void standardizeInLine(final double[] observations) {

        double theMin = observations[0];
        double theMax = observations[0];

        for (int index = 1; index < observations.length; index++) {
            if (theMin > observations[index]) {
                theMin = observations[index];
            }
            if (theMax < observations[index]) {
                theMax = observations[index];
            }
        }

        double theRange = theMax - theMin;
        if (theRange == 0.) {
            theRange = 1.;
        }

        for (int index = 0; index < observations.length; index++) {
            observations[index] -= theMin;
            observations[index] /= theRange;
        }
    }

    /**
     * The class constructor.
     *
     * @param weights      : The observation weights.
     * @param observations : the observations.
     */
    public static double[] subtractMean(final double[] observations) {

        double mean = 0.;

        for (int index = 0; index < observations.length; index++) {
            mean += observations[index];
        }

        mean /= observations.length;

        return subtractMean(observations, mean);
    }

    private static double[] subtractMean(final double[] observations, final double theMean) {

        final double[] meanSubtractedObservations = new double[observations.length];

        for (int index = 0; index < observations.length; index++) {
            meanSubtractedObservations[index] = observations[index] - theMean;
        }

        return meanSubtractedObservations;
    }

    /**
     * The class constructor.
     *
     * @param weights      : The observation weights.
     * @param observations : the observations.
     */
    public static double[] subtractMean(final double[] weights, final double[] observations) {

        double sumOfWeights = 0.;
        double mean = 0.;

        for (int index = 0; index < observations.length; index++) {
            sumOfWeights += weights[index];
            final double weightedObservation = weights[index] * observations[index];
            mean += weightedObservation;
        }

        mean /= sumOfWeights;

        return subtractMean(observations, mean);
    }

    /**
     * The class constructor.
     *
     * @param weights      : The observation weights.
     * @param observations : the observations.
     */
    public static void subtractMeanInLine(final double[] observations) {

        double mean = 0.;

        for (int index = 0; index < observations.length; index++) {
            mean += observations[index];
        }

        mean /= observations.length;

        subtractMeanInLine(observations, mean);
    }

    /**
     * Subtract the mean inline
     *
     * @param observations : the observations.
     * @param theMean      : The mean of the observations.
     */
    private static void subtractMeanInLine(final double[] observations, final double theMean) {

        for (int index = 0; index < observations.length; index++) {
            observations[index] -= theMean;
        }
    }

    /**
     * The class constructor.
     *
     * @param weights      : The observation weights.
     * @param observations : the observations.
     */
    public static void subtractMeanInLine(final double[] weights, final double[] observations) {

        double sumOfWeights = 0.;
        double mean = 0.;

        for (int index = 0; index < observations.length; index++) {
            sumOfWeights += weights[index];
            final double weightedObservation = weights[index] * observations[index];
            mean += weightedObservation;
        }

        mean /= sumOfWeights;

        subtractMeanInLine(observations, mean);
    }

    /**
     * The private class constructor.
     */
    private ObservationStatistics() {
    }
}
