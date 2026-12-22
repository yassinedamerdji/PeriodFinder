package periodfinder.module.containers;

import static org.junit.Assert.assertEquals;

import org.junit.Test;

import periodfinder.module.tools.UsefulFunctions;

public class ObservationStatisticsTest {

    /**
     * Test constructor method
     */
    @Test
    public void testConstructor() {

        final double[] arrayOriginal = new double[] { 1., 1. };
        final double[] normalizedWeights1 = new double[] { 0.5, 0.5 };

        final double[] array1 = arrayOriginal.clone();
        ObservationStatistics.subtractMeanInLine(normalizedWeights1, array1);
        final double variance1 = ObservationStatistics.computeVariance(normalizedWeights1, array1);
        assertEquals(variance1, 0., UsefulFunctions.EPSILON);

        final double[] array2 = arrayOriginal.clone();
        ObservationStatistics.subtractMeanInLine(array2);
        final double variance2 = ObservationStatistics.computeVariance(array2);
        assertEquals(variance2, 0., UsefulFunctions.EPSILON);

        final double[] array3 = arrayOriginal.clone();
        final double[] array4 = ObservationStatistics.subtractMean(normalizedWeights1, array3);
        final double variance3 = ObservationStatistics.computeVariance(normalizedWeights1, array4);
        assertEquals(variance3, 0., UsefulFunctions.EPSILON);

        final double[] array5 = arrayOriginal.clone();
        final double[] array6 = ObservationStatistics.subtractMean(array5);
        final double variance4 = ObservationStatistics.computeVariance(array6);
        assertEquals(variance4, 0., UsefulFunctions.EPSILON);

        final double[] array7 = new double[] { 1. };
        final double q901 = ObservationStatistics.computeQ90(array7);
        assertEquals(q901, 0., UsefulFunctions.EPSILON);

        final double[] array8 = new double[] { 1., 1., 1. };
        final double q902 = ObservationStatistics.computeQ90(array8);
        assertEquals(q902, 0., UsefulFunctions.EPSILON);

        final double[] array9 = arrayOriginal.clone();
        ObservationStatistics.standardizeInLine(array9);
        assertEquals(array9[0], 0., UsefulFunctions.EPSILON);
        assertEquals(array9[1], 0., UsefulFunctions.EPSILON);

        final double[] array10 = new double[] { 1., 2., 3. };
        final double[] array11 = ObservationStatistics.standardize(array10);
        assertEquals(array11[0], 0.0, UsefulFunctions.EPSILON);
        assertEquals(array11[1], 0.5, UsefulFunctions.EPSILON);
        assertEquals(array11[2], 1.0, UsefulFunctions.EPSILON);

        final double[] array12 = new double[] { 1., 1., 1. };
        final double[] array13 = ObservationStatistics.standardize(array12);
        assertEquals(array13[0], 0.0, UsefulFunctions.EPSILON);
        assertEquals(array13[1], 0.0, UsefulFunctions.EPSILON);
        assertEquals(array13[2], 0.0, UsefulFunctions.EPSILON);
    }
}
