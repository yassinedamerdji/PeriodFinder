package periodfinder.module.containers;

import static org.junit.Assert.assertEquals;
import static periodfinder.module.tools.UsefulFunctions.EPSILON;

import org.junit.Test;

import periodfinder.module.tools.UsefulFunctions;

public class TrigonometricNumberTest {

    /**
     * Test allocateArray method
     */
    @Test
    public void testAllocateArray() {
        assertEquals(TrigonometricNumber.allocateArray(0).length, 0);
        assertEquals(Double.isNaN(TrigonometricNumber.allocateArray(1)[0].getCosin()), true);
        assertEquals(Double.isNaN(TrigonometricNumber.allocateArray(1)[0].getSinus()), true);
    }

    /**
     * Test Constructor method
     */
    @Test
    public void testConstructor() {
        assertEquals(new TrigonometricNumber(UsefulFunctions.TWO_PI / 12.).getSinus(), 0.5, EPSILON);
        assertEquals(new TrigonometricNumber(UsefulFunctions.TWO_PI / 6.).getCosin(), 0.5, EPSILON);
    }

    /**
     * Test copy method
     */
    @Test
    public void testCopy() {

        final TrigonometricNumber a = new TrigonometricNumber();
        assertEquals(Double.isNaN(a.getCosin()), true);
        assertEquals(Double.isNaN(a.getSinus()), true);
        a.setAngle(0.);
        assertEquals(a.getCosin(), 1., EPSILON);
        assertEquals(a.getSinus(), 0., EPSILON);

        final TrigonometricNumber b = new TrigonometricNumber(Math.PI / 2.);
        a.copy(b);
        assertEquals(a.getCosin(), 0., EPSILON);
        assertEquals(a.getSinus(), 1., EPSILON);
    }
}
