/*
 * Date: 2026-12-29
 * Issue: realmarcin/MAK #148 (one rule for the value of a sample on both paths of MakeNull).
 * Purpose: Asks the method that gives the mask of the value, and the constant that gives its
 *          weighting, directly, with raw criteria that have values in two slots. Beside its
 *          value it prints that of the miners (Criterion.getExprCritTypes with weighting and
 *          the mean entry of isMeanCrit or USE_MEAN, and ValueBlock.computeFullCrit) and those
 *          of the rules MakeNull had: unchunked for a first criterion, unchunked for a later
 *          one, chunked. It also compares InterPolateNulls.neededInputs with what AssignCrit finds in
 *          a label, which decides what the run scores (issue 156).
 * Inputs:  none; the class path holds the jar under test. The method and the constant are
 *          reached by reflection, so that the probe also runs with a jar that has neither.
 * Outputs: one line ISSUE149 RULE per case, one line ISSUE149 LABELS over all criterion labels
 *          that -crits can pass whole, one line ISSUE149 NEEDS over the same labels alone and
 *          joined with MAXTF, and ISSUE149 RULE DONE.
 * Usage:   Issue149NullSettings starts it.
 */

import DataMining.AssignCrit;
import DataMining.Criterion;
import DataMining.MINER_STATIC;
import DataMining.ValueBlock;

import java.lang.reflect.Field;
import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.List;

public class Issue149RuleProbe {

    static final boolean[] INVERT = {true, true, true, true, true, true, true};

    static int index(String label) {
        for (int i = 0; i < MINER_STATIC.CRIT_LABELS.length; i++) if (MINER_STATIC.CRIT_LABELS[i].equalsIgnoreCase(label)) return i + 1;
        return label.equalsIgnoreCase("MAXTF") ? -10 : 0;
    }

    static double value(double[] raw, boolean weigh, boolean[] mask) {
        return ValueBlock.computeFullCrit(raw, weigh, mask, false);
    }

    public static void main(String[] args) throws Exception {
        Method method = null;
        boolean weigh = false;
        try {
            method = Class.forName("DataMining.MakeNull").getDeclaredMethod("valueMask", Criterion.class, boolean.class, boolean.class);
            method.setAccessible(true);
            Field f = Class.forName("DataMining.MakeNull").getDeclaredField("WEIGH_VALUE");
            f.setAccessible(true);
            weigh = f.getBoolean(null);
        } catch (NoSuchMethodException e) {
            method = null;
        }
        //label, then the two slots with a value, counted from 0: mean 0, MSE 1, regression 2, TF 9
        String[][] cases = {{"MEAN", "0", "9"}, {"MEAN", "0", "1"}, {"MEDRMEAN", "0", "9"}, {"MEDCMEAN", "0", "9"}, {"MSER", "1", "9"}, {"MSER", "1", "2"}, {"MAXTF", "9", "1"},
                {"MSER_MEDRMEAN", "0", "1"}, {"MSEC_MEDCMEAN", "0", "1"}, {"MSE_MEAN", "0", "1"}, {"BinaryRMAXTF", "1", "9"}, {"MSERMAXTF", "1", "9"}, {"feat", "8", "0"},
                //outside the rule of the miners: AssignCrit sets no mean for these (issue 158)
                {"MEANMAXTF", "0", "9"}, {"MEDRMEANMAXTF", "0", "9"}, {"MEDCMEANMAXTF", "0", "9"}};
        for (String[] c : cases) {
            double[] raw = new double[10];
            raw[Integer.parseInt(c[1])] = 0.5;
            raw[Integer.parseInt(c[2])] = 0.25;
            AssignCrit a = new AssignCrit(new String[]{c[0]});
            boolean mean = a.CRITmean[0] == 1, tf = a.CRITTF[0] == 1;
            Criterion criterion = new Criterion(a.CRITindex[0], mean, true, new int[3], tf, INVERT, false, false, false);
            //The miners have the index of a label of CRIT_LABELS, and none of these joins a criterion
            //and a mean: such a criterion is the index of the first with USE_MEAN in the parameter file.
            boolean useMean = c[0].indexOf('_') != -1;
            String own = useMean ? c[0].substring(0, c[0].indexOf('_')) : c[0].equals("MAXTF") ? c[0] : c[0].replace("MAXTF", "");
            if (index(own) == 0) throw new IllegalStateException("no such label: " + own);
            Criterion miners = new Criterion(index(own), useMean, true, new int[3], tf, INVERT, true, false, false);
            String label = MINER_STATIC.CRIT_LABELS[Math.max(0, a.CRITindex[0] - 1)];
            System.out.println("ISSUE149 RULE " + c[0] + " slots " + c[1] + "," + c[2]
                    + " method " + (method == null ? "absent" : "" + value(raw, weigh, (boolean[]) method.invoke(null, criterion, mean, false)))
                    + " miners " + value(raw, true, Criterion.getExprCritTypes(miners, true, miners.isMeanCrit || useMean, false))
                    + " first " + value(raw, a.CRITindex[0] < 1 || !label.toLowerCase().contains("binary"), Criterion.getExprCritTypes(criterion, false, false, false))
                    + " later " + value(raw, a.CRITindex[0] < 1 || !label.toLowerCase().contains("binary"), Criterion.getExprCritTypes(criterion, true, mean, false))
                    + " chunked " + value(raw, true, Criterion.getExprCritTypes(criterion, true, mean, false)));
        }
        //for every label of CRIT_LABELS that -crits passes whole and that gets a table: the mean of the label is
        //that of the miners. CRIT_LABELS holds no label joined with MAXTF; three of those have no mean here.
        int all = 0;
        List<String> other = new ArrayList<String>();
        for (String l : MINER_STATIC.CRIT_LABELS) {
            if (l.indexOf('_') != -1 || l.toLowerCase().contains("nonull")) continue;
            AssignCrit a = new AssignCrit(new String[]{l});
            all++;
            if ((a.CRITmean[0] == 1) != new Criterion(index(l), false, true, new int[3], false, INVERT, true, false, false).isMeanCrit) other.add(l);
        }
        System.out.println("ISSUE149 LABELS " + all + " other " + other);
        //what each label needs, by the method both programs ask, against the TF part and the index that AssignCrit gives
        try {
            Method needs = Class.forName("DataMining.InterPolateNulls").getDeclaredMethod("neededInputs", String.class);
            needs.setAccessible(true);
            int asked = 0;
            List<String> wrong = new ArrayList<String>();
            List<String> labels = new ArrayList<String>(java.util.Arrays.asList(MINER_STATIC.CRIT_LABELS));
            labels.add("maxtf");
            labels.add("FEAT");
            for (String l : labels) {
                if (l.indexOf('_') != -1 || l.toLowerCase().contains("nonull")) continue;
                for (String whole : l.toUpperCase().contains("MAXTF") ? new String[]{l} : new String[]{l, l + "MAXTF"}) {
                    AssignCrit a = new AssignCrit(new String[]{whole});
                    if (a.CRITindex[0] == 0) throw new IllegalStateException("not a known label: " + whole);
                    String want = (a.CRITTF[0] == 1 ? "-inTF,-genes," : "") + (a.CRITindex[0] == 166 || a.CRITindex[0] == 167 ? "-infeat," : "");
                    //the report has the label as it was given; InterPolateNulls asks with it in upper case
                    for (String form : new String[]{whole, whole.toUpperCase()}) {
                        String got = "";
                        for (String o : (String[]) needs.invoke(null, form)) got += o + ",";
                        asked++;
                        if (!got.equals(want)) wrong.add(form + " " + got + " not " + want);
                    }
                }
            }
            System.out.println("ISSUE149 NEEDS " + asked + " other " + wrong);
        } catch (NoSuchMethodException e) {
            System.out.println("ISSUE149 NEEDS absent");
        }
        System.out.println("ISSUE149 RULE DONE");
    }
}
