package periodfinder.algebraic;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import org.junit.Test;

import periodfinder.module.algebraic.SymmetricMatrix;

/**
 * This is a JUnit for DefinitePositiveMatrix class
 *
 * @author Y. Damerdji
 */
public class SymmetricMatrixTest {

    /** The matrix dimension */
    private static final int MATRIX_DIMENSION = 5;

    /**
     * Test the add method
     */
    @Test
    public void testAddMethod() {

        final SymmetricMatrix theMatrix = new SymmetricMatrix(2);
        theMatrix.set(0, 3.);
        theMatrix.set(1, 0, -2.);
        theMatrix.set(1, -5.);
        theMatrix.add(1, 0, 1);

        assertEquals(theMatrix.get(0), 3., 1e-10);
        assertEquals(theMatrix.get(1), -5., 1e-10);
        assertEquals(theMatrix.get(1, 0), -1, 1e-10);
    }

    /**
     * Test the copy method
     */
    @Test
    public void testCopy() {

        final SymmetricMatrix theSourceMatrix = new SymmetricMatrix(2);
        theSourceMatrix.set(0, 3.);
        theSourceMatrix.set(1, 0, -2.);
        theSourceMatrix.set(1, -5.);

        final SymmetricMatrix theDestinationMatrix = new SymmetricMatrix(2);
        theDestinationMatrix.copy(theSourceMatrix);

        assertEquals(theDestinationMatrix.get(0), theSourceMatrix.get(0), 1e-10);
        assertEquals(theDestinationMatrix.get(1), theSourceMatrix.get(1), 1e-10);
        assertEquals(theDestinationMatrix.get(1, 0), theSourceMatrix.get(1, 0), 1e-10);
    }

    /**
     * Test the toSquare method
     */
    @Test
    public void testCopyToSquareMethod() {

        final SymmetricMatrix theMatrix = new SymmetricMatrix(2);
        theMatrix.set(0, 3.);
        theMatrix.set(1, 0, -2.);
        theMatrix.set(1, -5.);
        final double[][] squareMatrix = new double[2][2];
        theMatrix.copyToSquare(squareMatrix);

        assertEquals(squareMatrix[0][0], 3., 1e-10);
        assertEquals(squareMatrix[1][0], -2., 1e-10);
        assertEquals(squareMatrix[0][1], -2., 1e-10);
        assertEquals(squareMatrix[1][1], -5., 1e-10);
    }

    /**
     * Test the getAbsMaxValue method
     */
    @Test
    public void testGetMaxAbsValue() {

        final SymmetricMatrix theMatrix = new SymmetricMatrix(2);
        theMatrix.set(0, 3.);
        theMatrix.set(1, 0, -2.);
        theMatrix.set(1, -5.);

        assertEquals(theMatrix.getMaxAbsValue(), 5., 1e-10);
    }

    /**
     * Test the getSubMatrix method
     */
    @Test
    public void testGetSubMatrixMethod() {

        final SymmetricMatrix theMatrix = new SymmetricMatrix(2);

        final SymmetricMatrix subMatrix1 = theMatrix.getSubMatrix(3);
        assertTrue(subMatrix1 == null);

        final SymmetricMatrix subMatrix2 = theMatrix.getSubMatrix(1);
        assertEquals(subMatrix2.size(), 1);
    }

    /**
     * Initialise the matrix
     *
     * @param dimension : the matrix dimension
     */
    @Test
    public void testMultiply1() {

        final SymmetricMatrix theMatrix = new SymmetricMatrix(MATRIX_DIMENSION);
        final double[] secondSide = new double[MATRIX_DIMENSION];

        int component = 1;
        theMatrix.set(0, 0, component);

        for (int iRow = 0; iRow < MATRIX_DIMENSION; iRow++) {

            secondSide[iRow] = iRow + 1;
            for (int iColumn = 0; iColumn <= iRow; iColumn++) {
                theMatrix.set(iRow, iColumn, component);
                component++;
            }
        }

        final double[] result = new double[MATRIX_DIMENSION];
        theMatrix.multiply(secondSide, result);

        assertEquals(result.length, 5);
        assertEquals(result[0], 100., 1e-10);
        assertEquals(result[1], 115., 1e-10);
        assertEquals(result[2], 133., 1e-10);
        assertEquals(result[3], 160., 1e-10);
        assertEquals(result[4], 205., 1e-10);
    }

    /**
     * Test the reset method
     */
    @Test
    public void testReset() {

        final SymmetricMatrix theMatrix = new SymmetricMatrix(2);
        theMatrix.set(0, 3.);
        theMatrix.set(1, 0, -2.);
        theMatrix.set(1, -5.);
        theMatrix.reset();

        assertEquals(theMatrix.get(0), 0., 1e-10);
        assertEquals(theMatrix.get(1), 0., 1e-10);
        assertEquals(theMatrix.get(1, 0), 0., 1e-10);
    }

    /**
     * Test the scale method
     */
    @Test
    public void testScale() {

        final SymmetricMatrix theMatrix = new SymmetricMatrix(MATRIX_DIMENSION);

        int component = 1;

        for (int iRow = 0; iRow < MATRIX_DIMENSION; iRow++) {

            for (int iColumn = 0; iColumn <= iRow; iColumn++) {
                theMatrix.set(iRow, iColumn, component);
                component++;
            }
        }

        final double theScale = 2.;
        theMatrix.scale(theScale);
        component = 1;

        for (int iRow = 0; iRow < MATRIX_DIMENSION; iRow++) {

            for (int iColumn = 0; iColumn <= iRow; iColumn++) {
                assertEquals(theMatrix.get(iRow, iColumn), component * theScale, 1e-10);
                component++;
            }
        }
    }

    /**
     * Test the size method
     */
    @Test
    public void testSizeMethod() {

        final SymmetricMatrix theMatrix = new SymmetricMatrix(2);
        assertEquals(theMatrix.size(), 2);
    }
}
