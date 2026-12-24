package periodfinder.module.algos;

import static org.junit.Assert.assertEquals;

import java.util.Arrays;

import org.junit.Test;

/**
 * This a set of Junit tests for SignificantPeakExtractor class.
 *
 * @author Y. Damerdji
 */
public class SignificantPeakExtractorTest {

    /**
     * Create an periodogram with Dirac peaks at every 2 frequencies.
     *
     * @param numberOfFrequencies : the number of frequencies in the peridogram.
     *
     * @return peridogram : the periodogram with Dirac peaks at every 2 frequencies.
     */
    private double[] makePeridogramMaximum(final int numberOfFrequencies) {

        final double[] peridogram = new double[numberOfFrequencies];
        for (int index = 1; index < numberOfFrequencies; index += 2) {
            peridogram[index] = 1.;
        }

        return peridogram;
    }

    /**
     * Create an periodogram with Dirac peaks at every 2 frequencies.
     *
     * @param numberOfFrequencies : the number of frequencies in the peridogram.
     *
     * @return peridogram : the periodogram with Dirac peaks at every 2 frequencies.
     */
    private double[] makePeridogramMinimum(final int numberOfFrequencies) {

        final double[] peridogram = new double[numberOfFrequencies];
        for (int index = 1; index < numberOfFrequencies; index += 2) {
            peridogram[index] = -1.;
        }

        return peridogram;
    }

    /**
     * Test get the extrema
     */
    @Test
    public void testGetExtrema() {

        final double threshold = 0.;
        final double threshold2 = 2.;
        final int numberOfFrequencies1 = 101;
        final int numberOfFrequencies2 = 5;
        final int halfNumberOfFrequencies1 = numberOfFrequencies1 / 2;
        final int halfNumberOfFrequencies2 = numberOfFrequencies2 / 2;

        /* Test with a long periodogram with maximum */
        final double[] peridogramMax1 = makePeridogramMaximum(numberOfFrequencies1);
        final SignificantPeakExtractor extractorMax1 = new SignificantPeakExtractor(peridogramMax1, true);
        final int[] indexMaxima11 = extractorMax1.getIndicesOfSignificantExtrema(threshold);
        final int[] indexMaxima12 = extractorMax1.getIndicesOfSignificantExtrema();
        assertEquals(indexMaxima11.length, indexMaxima12.length);
        for (int index = 0; index < indexMaxima11.length; index++) {
            assertEquals(indexMaxima11[index], 2 * index + 1);
            assertEquals(indexMaxima12[index], 2 * index + 1);
        }

        /* Test with a long periodogram with maximum */
        final double[] peridogramMin1 = makePeridogramMinimum(numberOfFrequencies1);
        final SignificantPeakExtractor extractorMin1 = new SignificantPeakExtractor(peridogramMin1, false);
        final int[] indexMinima11 = extractorMin1.getIndicesOfSignificantExtrema(threshold);
        final int[] indexMinima12 = extractorMin1.getIndicesOfSignificantExtrema();
        assertEquals(indexMinima11.length, indexMinima12.length);
        for (int index = 0; index < indexMinima11.length; index++) {
            assertEquals(indexMinima11[index], 2 * index + 1);
            assertEquals(indexMinima12[index], 2 * index + 1);
        }

        /* Test with a short periodogram with maximum */
        final double[] peridogramMax2 = makePeridogramMaximum(numberOfFrequencies2);
        final SignificantPeakExtractor extractorMax2 = new SignificantPeakExtractor(peridogramMax2, true);
        final int[] indexMaxima21 = extractorMax2.getIndicesOfSignificantExtrema(threshold);
        final int[] indexMaxima22 = extractorMax2.getIndicesOfSignificantExtrema();
        assertEquals(indexMaxima21.length, halfNumberOfFrequencies2);
        assertEquals(indexMaxima22.length, halfNumberOfFrequencies2);
        for (int index = 0; index < indexMaxima21.length; index++) {
            assertEquals(indexMaxima21[index], 2 * index + 1);
            assertEquals(indexMaxima22[index], 2 * index + 1);
        }

        /* Test with a short periodogram with minimum */
        final double[] peridogramMin2 = makePeridogramMinimum(numberOfFrequencies2);
        final SignificantPeakExtractor extractorMin2 = new SignificantPeakExtractor(peridogramMin2, false);
        final int[] indexMinima21 = extractorMin2.getIndicesOfSignificantExtrema(threshold);
        final int[] indexMinima22 = extractorMin2.getIndicesOfSignificantExtrema();
        assertEquals(indexMinima21.length, halfNumberOfFrequencies2);
        assertEquals(indexMinima22.length, halfNumberOfFrequencies2);
        for (int index = 0; index < indexMinima21.length; index++) {
            assertEquals(indexMinima21[index], 2 * index + 1);
            assertEquals(indexMinima22[index], 2 * index + 1);
        }

        /* Test with a NaN peridogram max */
        final double[] peridogramMax3 = new double[numberOfFrequencies2];
        Arrays.fill(peridogramMax3, Double.NaN);
        final SignificantPeakExtractor extractorMax3 = new SignificantPeakExtractor(peridogramMax3, true);
        final int[] indexMaxima31 = extractorMax3.getIndicesOfSignificantExtrema(threshold);
        final int[] indexMaxima32 = extractorMax3.getIndicesOfSignificantExtrema();
        assertEquals(indexMaxima31.length, 0);
        assertEquals(indexMaxima32.length, 0);

        /* Test with a NaN peridogram max */
        final double[] peridogramMin3 = new double[numberOfFrequencies2];
        Arrays.fill(peridogramMin3, Double.NaN);
        final SignificantPeakExtractor extractorMin3 = new SignificantPeakExtractor(peridogramMin3, true);
        final int[] indexMinima31 = extractorMin3.getIndicesOfSignificantExtrema(threshold);
        final int[] indexMinima32 = extractorMin3.getIndicesOfSignificantExtrema();
        assertEquals(indexMinima31.length, 0);
        assertEquals(indexMinima32.length, 0);

        /* Test with a NaN peridogram max with 1 peak in the middle */
        final double[] peridogramMax4 = new double[numberOfFrequencies1];
        Arrays.fill(peridogramMax4, Double.NaN);
        peridogramMax4[halfNumberOfFrequencies1 - 1] = 0.;
        peridogramMax4[halfNumberOfFrequencies1] = 1.;
        peridogramMax4[halfNumberOfFrequencies1 + 1] = 0.;
        final SignificantPeakExtractor extractorMax4 = new SignificantPeakExtractor(peridogramMax4, true);
        final int[] indexMaxima41 = extractorMax4.getIndicesOfSignificantExtrema(threshold);
        final int[] indexMaxima42 = extractorMax4.getIndicesOfSignificantExtrema();
        assertEquals(indexMaxima41.length, 1);
        assertEquals(indexMaxima42.length, 1);

        /* Test with a NaN peridogram max with 1 peak in the middle */
        final double[] peridogramMin4 = new double[numberOfFrequencies1];
        Arrays.fill(peridogramMin4, Double.NaN);
        peridogramMin4[halfNumberOfFrequencies1 - 1] = 0.;
        peridogramMin4[halfNumberOfFrequencies1] = -1.;
        peridogramMin4[halfNumberOfFrequencies1 + 1] = 0.;
        final SignificantPeakExtractor extractorMin4 = new SignificantPeakExtractor(peridogramMin4, false);
        final int[] indexMinima41 = extractorMin4.getIndicesOfSignificantExtrema(threshold);
        final int[] indexMinima42 = extractorMin4.getIndicesOfSignificantExtrema();
        assertEquals(indexMinima41.length, 1);
        assertEquals(indexMinima42.length, 1);

        /* Test with a peridogram max with an odd number of peaks */
        final double[] peridogramMax5 = makePeridogramMaximum(numberOfFrequencies1 + 3);
        final SignificantPeakExtractor extractorMax5 = new SignificantPeakExtractor(peridogramMax5, true);
        final int[] indexMaxima51 = extractorMax5.getIndicesOfSignificantExtrema(threshold2);
        final int[] indexMaxima52 = extractorMax5.getIndicesOfSignificantExtrema();
        assertEquals(indexMaxima51.length, 0);
        assertEquals(indexMaxima52.length, halfNumberOfFrequencies1 + 1);

        /* Test with a peridogram min with an odd number of peaks */
        final double[] peridogramMin5 = makePeridogramMinimum(numberOfFrequencies1 + 3);
        final SignificantPeakExtractor extractorMin5 = new SignificantPeakExtractor(peridogramMin5, false);
        final int[] indexMinima51 = extractorMin5.getIndicesOfSignificantExtrema(-threshold2);
        final int[] indexMinima52 = extractorMin5.getIndicesOfSignificantExtrema();
        assertEquals(indexMinima51.length, 0);
        assertEquals(indexMinima52.length, halfNumberOfFrequencies1 + 1);
    }
}
