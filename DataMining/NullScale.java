package DataMining;

import java.io.File;
import java.util.Locale;

/**
 * Which scale a null table holds, told by the name of its file and by nothing else. pcauchy takes
 * half the interquartile range (IQR) as its scale. The tables hold numbers only, so a guess from
 * them could be wrong by a factor of two (issue 40):
 * - halfIQR: half the IQR, as MakeNull writes it now;
 * - 0.5IQR: the full IQR, in spite of the name. Every table with this name was written so;
 * - sd, between two underscores: a standard deviation.
 * Only the name of the file counts, not its directory, and upper and lower case differ. They are
 * told apart by Locale.ROOT, because in Turkish the small letter of I is another one. The class
 * needs neither R nor JRI, because InterPolateNulls and MAKflow run without them.
 */
final class NullScale {
    /*The words in the names of the scale tables: half the IQR, and the full IQR.*/
    final static String HALF = "halfIQR", FULL = "0.5IQR";
    final static String[] WORDS = {FULL, HALF};
    private final static String SD = "_sd_";
    final static String ACCEPTED = "accepted are " + HALF + " (half the interquartile range, used as it is), " + FULL +
            " (the full interquartile range, halved when it is read) and sd between two underscores (a standard deviation, used as it is)";

    /**
     * Where the name holds just one of halfIQR and 0.5IQR, that word decides. An _sd_ before it
     * belongs to the name of the data and does not count; one after it is a second word.
     *
     * @param path of a scale table
     * @return true if its values are full interquartile ranges, which have to be halved
     * @throws IllegalArgumentException if the name does not tell; the message says why
     */
    static boolean isFull(String path) {
        String name = new File(path).getName();
        boolean half = holds(name, HALF), full = holds(name, FULL);
        String word = half ? HALF : FULL;
        int at = name.indexOf(word);
        String wrong = null;
        if (half && full)
            wrong = "holds both " + HALF + " and " + FULL;
        else if (half || full) {
            if (at == -1)
                wrong = "holds " + word + " in other upper and lower case";
            else if (name.toLowerCase(Locale.ROOT).indexOf(SD, at) != -1)
                wrong = "holds sd after " + word;
        } else if (name.indexOf(SD) == -1)
            wrong = "holds none of the words that say which scale it has";
        if (wrong != null)
            throw new IllegalArgumentException("the file name " + name + " " + wrong + ": " + ACCEPTED);
        return full;
    }

    /**
     * @param text
     * @return the word of the two for an interquartile range that a text holds, in any case of the
     *         letters, or null
     */
    static String wordIn(String text) {
        return holds(text, HALF) ? HALF : holds(text, FULL) ? FULL : null;
    }

    private static boolean holds(String text, String word) {
        return text.toLowerCase(Locale.ROOT).contains(word.toLowerCase(Locale.ROOT));
    }
}
