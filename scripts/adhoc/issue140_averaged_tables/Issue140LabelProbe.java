// Date: 2026-12-30
// Issue: realmarcin/MAK #141.
// Purpose: Prints what InterPolateNulls.averagedTables of the jar on the class path gives for
//          every criterion label that -crit of MAKflow accepts (MINER_STATIC.CRIT_LABELS). First one
//          line for every label, "LABEL" and the label; then for each "PROBE", the label, and the
//          names of its averaged tables or the refusal. The method is not public, so it is called by
//          reflection; on a jar without it the probe ends with status 1 after the LABEL lines.
//          It is started by Issue140AveragedTables, which compares the names with real files.
// Usage:   java -cp CLASSES:MAK_JAR Issue140LabelProbe PREFIX WORD   (WORD: 0.5IQR or halfIQR, as in the names of the scale tables)
import java.lang.reflect.Method;

public class Issue140LabelProbe {

    public static void main(String[] args) throws Exception {
        String[] labels = (String[]) Class.forName("DataMining.MINER_STATIC").getField("CRIT_LABELS").get(null);
        for (String l : labels) System.out.println("LABEL\t" + l.toUpperCase());
        Method m = Class.forName("DataMining.InterPolateNulls").getDeclaredMethod("averagedTables", String.class, String.class, String.class);
        m.setAccessible(true);
        for (String l : labels) {
            String names;
            try {
                names = "" + m.invoke(null, args[0], l.toUpperCase(), args[1]);
            } catch (java.lang.reflect.InvocationTargetException e) {
                names = "refused: " + e.getCause().getMessage();
            }
            System.out.println("PROBE\t" + l.toUpperCase() + "\t" + names);
        }
    }
}
