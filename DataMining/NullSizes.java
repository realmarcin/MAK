package DataMining;

import java.io.File;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * The block sizes that the name of a null table gives. A smoothed table holds numbers only, so nothing in
 * it says for which sizes they are. MAKflow puts the sizes into the names: _g2_200_e2_100_ is a table for 2
 * to 200 genes and 2 to 100 experiments, and a table with one column is for 2 to 200 genes. Only the name
 * of the file counts, not its directory. The name of the data comes first and can hold such a word too, so
 * the last one in the name counts. The class needs neither R nor JRI, because MAKflow runs without them.
 */
final class NullSizes {
    private final static Pattern SIZES = Pattern.compile("_g(\\d{1,8})_(\\d{1,8})_e(\\d{1,8})_(\\d{1,8})(?=_)");

    /**
     * @param path of a null table, or the start of one
     * @return the first and last number of genes and the first and last number of experiments, or null when
     *         the name does not give them
     */
    static int[] inName(String path) {
        Matcher m = last(path);
        if (m == null)
            return null;
        int[] ret = new int[4];
        for (int i = 0; i < 4; i++)
            ret[i] = Integer.parseInt(m.group(i + 1));
        return ret;
    }

    /**
     * @param path
     * @return the name of the file without its sizes, to compare it with that of other sizes, or null when
     *         the name does not give them
     */
    static String without(String path) {
        Matcher m = last(path);
        String name = new File(path).getName();
        return m == null ? null : name.substring(0, m.start()) + "_g_e" + name.substring(m.end());
    }

    private static Matcher last(String path) {
        String name = new File(path).getName();
        Matcher m = SIZES.matcher(name);
        int at = -1;
        while (m.find())
            at = m.start();
        return at != -1 && m.find(at) ? m : null;
    }
}
