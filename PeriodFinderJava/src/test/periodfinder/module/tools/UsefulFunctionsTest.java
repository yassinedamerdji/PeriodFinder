package periodfinder.module.tools;

import static org.junit.Assert.assertEquals;
import static periodfinder.module.tools.UsefulFunctions.EPSILON;

import org.junit.Test;

public class UsefulFunctionsTest {

    /**
     * Test computeFloatingPart method
     */
    @Test
    public void testComputeFloatingPart() {

        assertEquals(UsefulFunctions.computeFloatingPart(0.), 0., EPSILON);
        assertEquals(UsefulFunctions.computeFloatingPart(0.1), 0.1, EPSILON);
        assertEquals(UsefulFunctions.computeFloatingPart(-0.1), 0.9, EPSILON);
        assertEquals(UsefulFunctions.computeFloatingPart(-1e-17), 0., EPSILON);
        assertEquals(UsefulFunctions.computeFloatingPart(1e-17), 0., EPSILON);
    }

    /**
     * Test computeGCD method
     */
    @Test
    public void testComputeGCD() {

        assertEquals(Double.isNaN(UsefulFunctions.computeGCD(0., 1.)), true);
        assertEquals(Double.isNaN(UsefulFunctions.computeGCD(1., 0.)), true);
        assertEquals(UsefulFunctions.computeGCD(13., 2.), 1., EPSILON);
        assertEquals(UsefulFunctions.computeGCD(2., 13.), 1., EPSILON);
        assertEquals(UsefulFunctions.computeGCD(2., 4.), 2., EPSILON);
        final double trueGCD = 0.00000011589745358887;
        assertEquals(UsefulFunctions.computeGCD(trueGCD, 13. * trueGCD), trueGCD, EPSILON);
    }

    /**
     * Test computeNormalisedPhaseWithFrequency method
     */
    @Test
    public void testComputeNormalisedPhaseWithFrequency() {

        assertEquals(UsefulFunctions.computeNormalisedPhaseWithFrequency(10., 2.), 0., EPSILON);
    }

    /**
     * Test computeNormalisedPhaseWithFrequency method
     */
    @Test
    public void testComputeNormalisedPhaseWithPeriod() {

        assertEquals(UsefulFunctions.computeNormalisedPhaseWithPeriod(10., 2.), 0., EPSILON);
    }

    /**
     * Test computeUnnormalisedPhaseWithFrequency method
     */
    @Test
    public void testComputeUnnormalisedPhaseWithFrequency() {

        assertEquals(UsefulFunctions.computeUnnormalisedPhaseWithFrequency(10., 2.), 0., UsefulFunctions.EPSILON);
    }

    /**
     * Test computeUnnormalisedPhaseWithFrequency method
     */
    @Test
    public void testComputeUnnormalisedPhaseWithPeriod() {

        assertEquals(UsefulFunctions.computeUnnormalisedPhaseWithPeriod(10., 2.), 0., UsefulFunctions.EPSILON);
    }
}
