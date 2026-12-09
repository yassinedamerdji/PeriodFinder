package periodfinder.module.kepler;

//import org.apache.logging.log4j.LogManager;
//import org.apache.logging.log4j.Logger;

import periodfinder.module.containers.TrigonometricNumber;
import periodfinder.module.tools.UsefulFunctions;

/**
 * This class is a track table of cosine and sine of true anomalies.
 *
 * @author Y. Damerdji
 */
public class PrecomputedTrueAnomalies {

    // We replace the logger by System.out.println
    // private static final Logger LOGGER =
    // LogManager.getLogger(PrecomputedTrueAnomalies.class);

    /** The grid of phase : for interpolation */
    /** Length of the grid */
    private static final int PHASE_GRID_LENGTH = 1 << 13;

    /** The grid of phase : for interpolation */
    /** Length of the grid */
    private static final int PHASE_GRID_LENGTH_MINUS_ONE = PHASE_GRID_LENGTH - 1;

    /** The grid of eccentricity : for interpolation */
    /** Length of the grid */
    private static final int ECCENTRICITY_GRID_LENGTH = 1000;

    /** The highest possible value of the eccentricity */
    private static final int ECCENTRICITY_GRID_LENGTH_MINUS_ONE = ECCENTRICITY_GRID_LENGTH - 1;

    /** The matrixes of cos(TrueAnomalies) and sin(TrueAnomalies) */
    /** cos(TrueAnomalies) track table */
    private final double[][] cosinTrueAnomaliesPlusEccentricity;

    /** sin(TrueAnomalies) track table */
    private final double[][] sinusTrueAnomalies;

    /**
     * Class constructor : fill the track tables.
     */
    public PrecomputedTrueAnomalies() {

        /*
         * We add a case at the end to avoid index out of bounds due to numerical
         * instabilities
         */
        cosinTrueAnomaliesPlusEccentricity = new double[ECCENTRICITY_GRID_LENGTH][PHASE_GRID_LENGTH];
        sinusTrueAnomalies = new double[ECCENTRICITY_GRID_LENGTH][PHASE_GRID_LENGTH];
        /* Compute the preallocated tables */
        prepareTables();
    }

    /**
     * Compute cos(TrueAnomaly) and sinus(TrueAnomaly) either by interpolation (if
     * doInterpolate = true) or directly
     *
     * @param observationDate        : The observation date.
     * @param thePeriod              : The period.
     * @param theTimeOfPeriastron    : The time of periastron.
     * @param theEccentricity        : The eccentricity.
     * @param theTrigonometricNumber : The container for cosinus and sinus true
     *                               anomalies.
     */
    public final void computeCosinAndSinusTrueAnomaly(final double observationDate, final double theFrequency,
            double theTimeOfPeriastron, final double theEccentricity,
            final TrigonometricNumber theTrigonometricNumber) {

        final double deltaDate = observationDate - theTimeOfPeriastron;
        final double normalizedMeanAnomaly = UsefulFunctions.computeNormalisedPhaseWithFrequency(deltaDate,
                theFrequency);

        /* This cast is much faster than Math.floor method */
        int indexOfPhase = (int) (normalizedMeanAnomaly * PHASE_GRID_LENGTH);
        if (indexOfPhase > PHASE_GRID_LENGTH_MINUS_ONE) {
            indexOfPhase = PHASE_GRID_LENGTH_MINUS_ONE;
        }

        int indexOfEccentricity = (int) (theEccentricity * ECCENTRICITY_GRID_LENGTH);
        if (indexOfEccentricity > ECCENTRICITY_GRID_LENGTH_MINUS_ONE) {
            indexOfEccentricity = ECCENTRICITY_GRID_LENGTH_MINUS_ONE;
        }

        theTrigonometricNumber.setCosin(cosinTrueAnomaliesPlusEccentricity[indexOfEccentricity][indexOfPhase]);
        theTrigonometricNumber.setSinus(sinusTrueAnomalies[indexOfEccentricity][indexOfPhase]);
    }

    /**
     * Solver Kepler's 2nd equation E = M + e sinE.
     *
     * @param meanAnomaly  : the mean anomaly.
     * @param eccentricity : the eccentricity.
     *
     * @return the eccentric anomaly.
     */
    private final double mean2EccentricAnomaly(final double meanAnomaly, final double eccentricity) {

        final double deltaAnomalyLimit = 2.e-14;
        double tempEccentricAnomaly = meanAnomaly + (eccentricity * Math.sin(meanAnomaly))
                / Math.sqrt(1. - 2. * eccentricity * Math.cos(meanAnomaly) + eccentricity * eccentricity);

        int iter = 0;

        while (iter < 100) {

            final double eccentricAnomaly = tempEccentricAnomaly
                    + (meanAnomaly + eccentricity * Math.sin(tempEccentricAnomaly) - tempEccentricAnomaly)
                            / (1 - eccentricity * Math.cos(tempEccentricAnomaly));
            final double deltaAnomaly = eccentricAnomaly - tempEccentricAnomaly;

            if (Math.abs(deltaAnomaly) < deltaAnomalyLimit) {
                return eccentricAnomaly;
            }

            tempEccentricAnomaly = eccentricAnomaly;
            iter = iter + 1;
        }

        return Double.NaN;
    }

    /**
     * Fill track tables.
     */
    private void prepareTables() {

        int indexOfEccentrcity = 0;

        final double eccentricityGridStep = 1. / ECCENTRICITY_GRID_LENGTH;
        final double phaseGridStep = 1. / PHASE_GRID_LENGTH;
        final double twoPiPhaseStep = UsefulFunctions.TWO_PI * phaseGridStep;

        while (indexOfEccentrcity < ECCENTRICITY_GRID_LENGTH) {

            final double eccentricity = indexOfEccentrcity * eccentricityGridStep;
            final double squareRootOfEccentricity = Math.sqrt(1 - eccentricity * eccentricity);
            int indexOfPhase = 0;

            while (indexOfPhase < PHASE_GRID_LENGTH) {

                final double meanAnomaly = indexOfPhase * twoPiPhaseStep;
                final double eccentricAnomaly = mean2EccentricAnomaly(meanAnomaly, eccentricity);
                if (Double.isNaN(eccentricAnomaly)) {

                    System.out.println("eccentricAnomaly computation doest not comverge for meanAnomaly = "
                            + meanAnomaly + " and e = " + eccentricity);
                } else {

                    final double cosinEccentricAnomaly = Math.cos(eccentricAnomaly);
                    final double sinusEccentricAnomaly = Math.sin(eccentricAnomaly);
                    final double denominator = 1 - eccentricity * cosinEccentricAnomaly;
                    cosinTrueAnomaliesPlusEccentricity[indexOfEccentrcity][indexOfPhase] = (cosinEccentricAnomaly
                            - eccentricity) / denominator + eccentricity;
                    sinusTrueAnomalies[indexOfEccentrcity][indexOfPhase] = squareRootOfEccentricity
                            * sinusEccentricAnomaly / denominator;
                }

                indexOfPhase++;
            }

            indexOfEccentrcity++;
        }
    }
}