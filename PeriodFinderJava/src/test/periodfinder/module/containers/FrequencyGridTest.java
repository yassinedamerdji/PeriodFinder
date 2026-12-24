package periodfinder.module.containers;

import static org.junit.Assert.assertEquals;

import org.junit.Test;

import periodfinder.module.tools.UsefulFunctions;

public class FrequencyGridTest {

    /**
     * Test Constructor method
     */
    @Test
    public void testConstructor() {

        final double[] dates = new double[] { 0., 1., 2. };

        final FrequencyGrid theFrequencyGrid1 = new FrequencyGrid(dates, 1., 1.);
        assertEquals(theFrequencyGrid1.getTotalTimeSpan(), 2., UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid1.getLowestFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid1.getStepOfFrequency(), 1. / 6, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid1.getNyquistFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid1.getHighestFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid1.getNumberOfTrialFrequencies(), 1);

        final FrequencyGrid theFrequencyGrid2 = new FrequencyGrid(dates, 2., 0.5);
        assertEquals(theFrequencyGrid2.getTotalTimeSpan(), 2., UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid2.getLowestFrequency(), 0.25, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid2.getStepOfFrequency(), 1. / 6, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid2.getNyquistFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid2.getHighestFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid2.getNumberOfTrialFrequencies(), 2);

        final FrequencyGrid theFrequencyGrid3 = new FrequencyGrid(dates, 2., 0.4);
        assertEquals(theFrequencyGrid3.getTotalTimeSpan(), 2., UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid3.getLowestFrequency(), 0.25, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid3.getStepOfFrequency(), 1. / 6, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid3.getNyquistFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid3.getHighestFrequency(), 0.4, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid3.getNumberOfTrialFrequencies(), 1);
        assertEquals(theFrequencyGrid3.getTrialFrequencies().length, 1);
        assertEquals(theFrequencyGrid3.getTrialFrequencies()[0], 0.25, UsefulFunctions.EPSILON);

        final FrequencyGrid theFrequencyGrid4 = new FrequencyGrid(dates, 0.2);
        assertEquals(theFrequencyGrid4.getTotalTimeSpan(), 2., UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid4.getLowestFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid4.getStepOfFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid4.getNyquistFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid4.getHighestFrequency(), 0.2, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid4.getNumberOfTrialFrequencies(), 0);

        final FrequencyGrid theFrequencyGrid5 = new FrequencyGrid(dates, 1.0);
        assertEquals(theFrequencyGrid5.getTotalTimeSpan(), 2., UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid5.getLowestFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid5.getStepOfFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid5.getNyquistFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid5.getHighestFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid5.getNumberOfTrialFrequencies(), 1);

        final FrequencyGrid theFrequencyGrid6 = new FrequencyGrid(dates, 1., 0.2, 1.);
        assertEquals(theFrequencyGrid6.getTotalTimeSpan(), 2., UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid6.getLowestFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid6.getStepOfFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid6.getNyquistFrequency(), 0.5, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid6.getHighestFrequency(), 0.2, UsefulFunctions.EPSILON);
        assertEquals(theFrequencyGrid6.getNumberOfTrialFrequencies(), 0);
    }
}
