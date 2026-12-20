package periodfinder.module.algos;

/**
 * The types of Fourier series expansions.
 *
 * @author Y. Damerdji
 *
 */
public enum FourierSeriesType {

    /** Expansion with a fixed length */
    FIXED_LENGTH,

    /** Expansion with a minimum significant length */
    LOWER_LENGTH,

    /** Expansion with a maximum significant length */
    HIGHER_LENGTH;
}
