package periodfinder.module.containers;

import java.util.Arrays;

/**
 * Compute the weighted mean and variance of an aarray of observations.
 *
 * @author Y. Damerdji
 *
 */
public final class ObservationStatistics {

    /**
     * Compute the 90% inter quantile distance.
     *
     * @param observations : the observations.
     *
     * @return the 90% inter quantile distance.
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
     * Compute the variance of a mean subtracted array (= sum of squares).
     *
     * @param meanSubtractedObservations : the mean subtracted array.
     *
     * @return variance : the variance.
     */
    public static double computeVariance(final double[] meanSubtractedObservations) {

        double variance = 0.;

        for (final double oneObservation : meanSubtractedObservations) {
            variance += oneObservation * oneObservation;
        }

        variance /= meanSubtractedObservations.length;

        return variance;
    }

    /**
     * Compute the variance of a mean subtracted array (= weighted sum of squares).
     *
     * @param normalizedWeights          : The statistical weights.
     * @param meanSubtractedObservations : the mean subtracted array.
     *
     * @return variance : the variance.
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
     * Standardize the input array to [0,1] : subtract the minimum and divide by the
     * range.
     *
     * @param observations : the observations.
     *
     * @return standirdizeObservations : the standardized observations.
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
     * Standardize in place the input array to [0,1] : subtract the minimum and
     * divide by the range.
     *
     * @param observations : the observations.
     *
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
     * Subtract the mean of the input array.
     *
     * @param observations : the observations.
     *
     * @return the mean subtracted observations.
     */
    public static double[] subtractMean(final double[] observations) {

        double mean = 0.;

        for (final double oneObservation : observations) {
            mean += oneObservation;
        }

        mean /= observations.length;

        return subtractMean(observations, mean);
    }

    /**
     * Subtract the mean of the input array.
     *
     * @param observations : the observations.
     * @param theMean      : the mean of the observations.
     *
     * @return meanSubtractedObservations : the mean subtracted observations.
     */
    private static double[] subtractMean(final double[] observations, final double theMean) {

        final double[] meanSubtractedObservations = new double[observations.length];

        for (int index = 0; index < observations.length; index++) {
            meanSubtractedObservations[index] = observations[index] - theMean;
        }

        return meanSubtractedObservations;
    }

    /**
     * Subtract the mean of the input array.
     *
     * @param weights      : the statistical weights.
     * @param observations : the observations.
     *
     * @return the mean subtracted observations.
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
     * Subtract in place the mean of the input array.
     *
     * @param observations : the observations.
     */
    public static void subtractMeanInLine(final double[] observations) {

        double mean = 0.;

        for (final double oneObservation : observations) {
            mean += oneObservation;
        }

        mean /= observations.length;

        subtractMeanInLine(observations, mean);
    }

    /**
     * Subtract in place the mean of the input array.
     *
     * @param observations : the observations.
     * @param theMean      : the mean of the observations.
     */
    private static void subtractMeanInLine(final double[] observations, final double theMean) {

        for (int index = 0; index < observations.length; index++) {
            observations[index] -= theMean;
        }
    }

    /**
     * Subtract in place the mean of the input array.
     *
     * @param weights      : the statistical weights.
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
