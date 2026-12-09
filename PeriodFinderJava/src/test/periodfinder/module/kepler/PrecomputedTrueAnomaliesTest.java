package periodfinder.module.kepler;

import static org.junit.Assert.assertEquals;

import org.junit.Test;

import periodfinder.module.containers.TrigonometricNumber;
import periodfinder.module.tools.UsefulFunctions;

public class PrecomputedTrueAnomaliesTest {

    /**
     * Test Constructor method
     */
    @Test
    public void testConstructor() {

        final PrecomputedTrueAnomalies thePrecomputedTrueAnomalies = new PrecomputedTrueAnomalies();
        final TrigonometricNumber theTrigonometricNumber = new TrigonometricNumber();

        thePrecomputedTrueAnomalies.computeCosinAndSinusTrueAnomaly(0, 1, 0, 0, theTrigonometricNumber);
        assertEquals(theTrigonometricNumber.getCosin(), 1., UsefulFunctions.EPSILON);
        assertEquals(theTrigonometricNumber.getSinus(), 0., UsefulFunctions.EPSILON);

        thePrecomputedTrueAnomalies.computeCosinAndSinusTrueAnomaly(0.5, 1, 0, 0, theTrigonometricNumber);
        assertEquals(theTrigonometricNumber.getCosin(), -1, UsefulFunctions.EPSILON);
        assertEquals(theTrigonometricNumber.getSinus(), 0., 2. * UsefulFunctions.EPSILON);

        thePrecomputedTrueAnomalies.computeCosinAndSinusTrueAnomaly(0.25, 1, 0, 0, theTrigonometricNumber);
        assertEquals(theTrigonometricNumber.getCosin(), 0., UsefulFunctions.EPSILON);
        assertEquals(theTrigonometricNumber.getSinus(), 1., UsefulFunctions.EPSILON);
    }
}
