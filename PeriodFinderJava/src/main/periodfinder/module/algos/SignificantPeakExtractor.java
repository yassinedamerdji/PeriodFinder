package periodfinder.module.algos;

import java.util.Arrays;

import org.apache.commons.numbers.gamma.Erf;

/**
 * This class is dedicated to find the significant frequencies / periods given a
 * threshold
 *
 * @author Y. Damerdji
 */
public final class SignificantPeakExtractor {

    /** 0.6827 = integral of a normal from -sigma to 1 sigma */
    private static final double ONE_SIGMA_PERCENTAGE_LEVEL = Erf.value(1. / Math.sqrt(2.));

    /** (1 - 0.6827) / 2 */
    private static final double M1SIGMA = (1. - ONE_SIGMA_PERCENTAGE_LEVEL) / 2.;

    /** 1. - (1 - 0.6827) / 2 */
    private static final double ONE_MINUS_M1SIGMA = 1. - M1SIGMA;

    /** We accept all extrema when there are less than 100 */
    private static final int MINIMUM_NUMBER_EXTREMA = 10;

    /** The default threshold is the median +/- SIGMA_ROBUST_FACTOR * sigma */
    private static final double SIGMA_ROBUST_FACTOR = 5.;

    /** The peridogram. */
    private final double[] peridogram;

    /** True if the peridogram has to be maximized, false when it is minimized. */
    private final boolean isMaximized;

    /** The index of all extrema */
    private final int[] indexOfAllExtrema;

    /**
     * Class constructor.
     *
     * @param inputPeridogram  : The periodogram.
     * @param inputIsMaximized : True if the periodogram has to be maximized, false
     *                         when it is minimized.
     */
    public SignificantPeakExtractor(final double[] inputPeridogram, final boolean inputIsMaximized) {

        peridogram = inputPeridogram;
        isMaximized = inputIsMaximized;
        if (isMaximized) {
            indexOfAllExtrema = fillIndexOfMaxima();
        } else {
            indexOfAllExtrema = fillIndexOfMinima();
        }
    }

    /**
     * Extract the indices of all maxima.
     *
     * @return maximimaIndices : the indices of all maxima.
     */
    private int[] fillIndexOfMaxima() {

        final int[] temporaryMaximimaIndices = new int[peridogram.length];

        int numberOfPeriodogramPeaks = 0;
        boolean spectrumIncreasesBefore = true;
        double peridogramBefore = Double.NEGATIVE_INFINITY;
        int indexMinusOne = -1;
        int index = 0;

        while (index < peridogram.length) {

            if (Double.isNaN(peridogram[index])) {

                /* Skip the frequency */
                // indexMinusOne = index;
                index++;
                continue;

            } else {

                final boolean spectrumIncreases;

                /* Check if it is a local maximum */
                if (peridogram[index] >= peridogramBefore) {

                    spectrumIncreases = true;

                } else {

                    spectrumIncreases = false;

                    if (spectrumIncreasesBefore) {

                        temporaryMaximimaIndices[numberOfPeriodogramPeaks] = indexMinusOne;
                        numberOfPeriodogramPeaks++;
                    }
                }

                peridogramBefore = peridogram[index];
                spectrumIncreasesBefore = spectrumIncreases;
            }

            indexMinusOne = index;
            index++;
        }

        final int[] maximimaIndices = new int[numberOfPeriodogramPeaks];
        System.arraycopy(temporaryMaximimaIndices, 0, maximimaIndices, 0, numberOfPeriodogramPeaks);

        return maximimaIndices;
    }

    /**
     * Extract the indices of all minima.
     *
     * @return minimimaIndices : the indices of all minima.
     */
    private int[] fillIndexOfMinima() {

        final int[] temporaryMinimimaIndices = new int[peridogram.length];

        int numberOfPeriodogramPeaks = 0;
        boolean spectrumDecreasesBefore = true;
        double peridogramBefore = Double.POSITIVE_INFINITY;
        int indexMinusOne = -1;
        int index = 0;

        while (index < peridogram.length) {

            if (Double.isNaN(peridogram[index])) {

                /* Skip the frequency */
                // indexMinusOne = index;
                index++;
                continue;

            } else {

                final boolean spectrumDecreases;

                /* Check if it is a local minimum */
                if (peridogram[index] <= peridogramBefore) {

                    spectrumDecreases = true;

                } else {

                    spectrumDecreases = false;

                    if (spectrumDecreasesBefore) {

                        temporaryMinimimaIndices[numberOfPeriodogramPeaks] = indexMinusOne;
                        numberOfPeriodogramPeaks++;
                    }
                }

                peridogramBefore = peridogram[index];
                spectrumDecreasesBefore = spectrumDecreases;
            }

            indexMinusOne = index;
            index++;
        }

        final int[] minimimaIndices = new int[numberOfPeriodogramPeaks];
        System.arraycopy(temporaryMinimimaIndices, 0, minimimaIndices, 0, numberOfPeriodogramPeaks);

        return minimimaIndices;
    }

    /**
     * Get the indices of significant extrema. The threshold is the median + 5 times
     * the sigma robust. If there are less than 10 extrema, return them all.
     *
     * @return finalIndices : the indices of significant extrema.
     */
    public int[] getIndicesOfSignificantExtrema() {

        /* Accept all the extrema when there are less than MINIMUM_NUMBER_EXTREMA */
        if (indexOfAllExtrema.length < MINIMUM_NUMBER_EXTREMA) {
            return indexOfAllExtrema;
        }

        final double[] subPeridogram = new double[indexOfAllExtrema.length];
        for (int index = 0; index < indexOfAllExtrema.length; index++) {
            subPeridogram[index] = peridogram[indexOfAllExtrema[index]];
        }

        /* Find the median */
        Arrays.sort(subPeridogram);
        final int indexHalf = indexOfAllExtrema.length / 2;
        final double theMedianPeak;

        if (indexOfAllExtrema.length % 2 == 0) {
            theMedianPeak = 0.5 * (subPeridogram[indexHalf - 1] + subPeridogram[indexHalf]);

        } else {
            theMedianPeak = subPeridogram[indexHalf];
        }

        /* Find the sigma robust */
        final double t1 = M1SIGMA * (indexOfAllExtrema.length - 1);
        final int i1 = (int) t1;
        final int i1PlusOne = i1 + 1;
        final double left = (i1PlusOne - t1) * subPeridogram[i1] + (t1 - i1) * subPeridogram[i1PlusOne];
        final double t2 = ONE_MINUS_M1SIGMA * (indexOfAllExtrema.length - 1);
        final int i2 = (int) t2;
        final int i2PlusOne = i2 + 1;
        final double right = (i2PlusOne - t2) * subPeridogram[i2] + (t2 - i2) * subPeridogram[i2PlusOne];
        final double theSigma = (right - left) / 2.0;

        final double theThreshold;
        if (isMaximized) {
            theThreshold = theMedianPeak + SIGMA_ROBUST_FACTOR * theSigma;
        } else {
            theThreshold = theMedianPeak - SIGMA_ROBUST_FACTOR * theSigma;
        }

        return getIndicesOfSignificantExtrema(theThreshold);
    }

    /**
     * Get the indices of significant extrema.
     *
     * @param theThreshold : the applied threshold.
     *
     * @return finalIndices : the indices of significant extrema.
     */
    public int[] getIndicesOfSignificantExtrema(final double theThreshold) {

        final int[] temporaryArray = new int[indexOfAllExtrema.length];
        int numberOfExtrema = 0;

        if (isMaximized) {

            for (int index = 0; index < indexOfAllExtrema.length; index++) {
                if (peridogram[indexOfAllExtrema[index]] >= theThreshold) {
                    temporaryArray[numberOfExtrema] = indexOfAllExtrema[index];
                    numberOfExtrema++;
                }
            }

        } else {

            for (int index = 0; index < indexOfAllExtrema.length; index++) {
                if (peridogram[indexOfAllExtrema[index]] <= theThreshold) {
                    temporaryArray[numberOfExtrema] = indexOfAllExtrema[index];
                    numberOfExtrema++;
                }
            }
        }

        final int[] finalIndices = new int[numberOfExtrema];
        System.arraycopy(temporaryArray, 0, finalIndices, 0, numberOfExtrema);

        return finalIndices;
    }
}
