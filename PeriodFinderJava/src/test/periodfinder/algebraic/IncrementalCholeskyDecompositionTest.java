package periodfinder.algebraic;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.Random;

import org.junit.Test;

import periodfinder.module.algebraic.IncrementalCholeskyDecomposition;
import periodfinder.module.algebraic.SymmetricMatrix;

/**
 * This is a JUnit for the IncrementalCholeskyDecomposition
 *
 * @author Y. Damerdji
 */
public class IncrementalCholeskyDecompositionTest {

    /**
     * Test the Cholesky decomposition using a random matrix
     */
    @Test()
    public void testWithRandomMatrix() {

        final int numberOfRows = 100;
        final int matrixDimension = 4;
        final int matrixDimensionMinusOne = matrixDimension - 1;
        final double[][] matrixOfDerivatives = new double[numberOfRows][matrixDimension];
        final SymmetricMatrix curvatureMatrix = new SymmetricMatrix(matrixDimension);
        final double[] secondSide = new double[matrixDimension];
        final double[] realFitCoeffficients = new double[matrixDimension];
        final double[] fitCoeffficients = new double[matrixDimension];
        final Random myRandom = new Random(0L);

        /* Fill the matrix of derivatives */
        for (int indexOfRow = 0; indexOfRow < numberOfRows; indexOfRow++) {
            for (int indexOfColumn = 0; indexOfColumn < matrixDimension; indexOfColumn++) {
                matrixOfDerivatives[indexOfRow][indexOfColumn] = myRandom.nextDouble();
            }
        }

        /* Compute the curvatureMatrix */
        double theSum;
        int k;

        for (int indexOfColumn1 = 0; indexOfColumn1 < matrixDimension; indexOfColumn1++) {
            for (int indexOfColumn2 = 0; indexOfColumn2 <= indexOfColumn1; indexOfColumn2++) {

                theSum = 0.;
                k = 0;

                while (k < numberOfRows) {

                    theSum += matrixOfDerivatives[k][indexOfColumn1] * matrixOfDerivatives[k][indexOfColumn2];
                    k++;
                }

                /* curvatureMatrix is symmetric */
                curvatureMatrix.set(indexOfColumn1, indexOfColumn2, theSum);
            }
        }

        /* Generate a known realFitCoeffficients */
        /* Now we fill secondSide using a known realFitCoeffficients */
        for (int indexOfRow = 0; indexOfRow < matrixDimension; indexOfRow++) {

            realFitCoeffficients[indexOfRow] = myRandom.nextDouble();
        }

        /* Now we fill secondSide using a known realFitCoeffficients */
        curvatureMatrix.multiply(realFitCoeffficients, secondSide);

        /* Start the tests */
        final IncrementalCholeskyDecomposition myDecomposition = new IncrementalCholeskyDecomposition(matrixDimension);

        /* Test is no problem on the decomposition */
        boolean isSingular = myDecomposition.decompose(curvatureMatrix);
        assertFalse(isSingular);

        /* Test the solve method */
        myDecomposition.solveSystem(secondSide, fitCoeffficients);
        for (int index = 0; index < matrixDimension; index++) {
            assertEquals(fitCoeffficients[index], realFitCoeffficients[index], 1e-10);
        }

        /* reset and redo */
        myDecomposition.reset();
        isSingular = myDecomposition.decompose(curvatureMatrix, 0, matrixDimensionMinusOne);
        assertFalse(isSingular);

        /* Test the solve method */
        myDecomposition.solveSystem(secondSide, fitCoeffficients, matrixDimensionMinusOne);
        for (int index = 0; index < matrixDimension; index++) {
            assertEquals(fitCoeffficients[index], realFitCoeffficients[index], 1e-10);
        }

        /* Now, we make a non definite positive matrix and we decompose it */
        myDecomposition.reset();

        for (int indexOfColumn = 1; indexOfColumn < matrixDimension; indexOfColumn++) {
            curvatureMatrix.set(indexOfColumn, 1, curvatureMatrix.get(indexOfColumn, 0));
        }

        curvatureMatrix.set(0, -1);
        isSingular = myDecomposition.decompose(curvatureMatrix);
        assertTrue(isSingular);

        /* Now, we make a zero matrix and we decompose it */
        myDecomposition.reset();

        for (int indexOfRow = 0; indexOfRow < matrixDimension; indexOfRow++) {
            curvatureMatrix.set(indexOfRow, 1.);
            for (int indexOfColumn = 0; indexOfColumn < indexOfRow; indexOfColumn++) {
                curvatureMatrix.set(indexOfRow, indexOfColumn, 0.);
            }
        }

        curvatureMatrix.set(0, 0.);

        isSingular = myDecomposition.decompose(curvatureMatrix);
        assertTrue(isSingular);

        /* Now, we make a non definite matrix and we decompose it */
        myDecomposition.reset();

        for (int indexOfRow = 0; indexOfRow < matrixDimension; indexOfRow++) {
            curvatureMatrix.set(indexOfRow, 1.);
            for (int indexOfColumn = 0; indexOfColumn < indexOfRow; indexOfColumn++) {
                curvatureMatrix.set(indexOfRow, indexOfColumn, 1.);
            }
        }

        isSingular = myDecomposition.decompose(curvatureMatrix);
        assertTrue(isSingular);

        /* Now, we make a singular matrix and we decompose it */
        myDecomposition.reset();

        for (int indexOfRow = 0; indexOfRow < matrixDimension; indexOfRow++) {
            curvatureMatrix.set(indexOfRow, 1.);
            for (int indexOfColumn = 0; indexOfColumn < indexOfRow; indexOfColumn++) {
                curvatureMatrix.set(indexOfRow, indexOfColumn, 1. - 1e-15);
            }
        }

        isSingular = myDecomposition.decompose(curvatureMatrix);
        assertTrue(isSingular);
    }
}
