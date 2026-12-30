// Date: 2026-12-30
// Issue: realmarcin/MAK #141.
// Purpose: Prints what InterPolateNulls.averagedTables of the jar on the class path gives for
//          every criterion label that -crit of MAKflow accepts (MINER_STATIC.CRIT_LABELS): one line
//          for a label, "PROBE", the label, and the names of its averaged tables. The method is not
//          public, so it is called by reflection; on a jar without it the probe ends with status 1.
//          It is started by Issue140AveragedTables, which compares the names with real files.
// Usage:   java -cp CLASSES:MAK_JAR Issue140LabelProbe PREFIX
import java.lang.reflect.Method;

public class Issue140LabelProbe {

    public static void main(String[] args) throws Exception {
        String[] labels = (String[]) Class.forName("DataMining.MINER_STATIC").getField("CRIT_LABELS").get(null);
        Method m = Class.forName("DataMining.InterPolateNulls").getDeclaredMethod("averagedTables", String.class, String.class);
        m.setAccessible(true);
        for (String l : labels) {
            String names;
            try {
                names = "" + m.invoke(null, args[0], l.toUpperCase());
            } catch (java.lang.reflect.InvocationTargetException e) {
                names = "refused: " + e.getCause().getMessage();
            }
            System.out.println("PROBE\t" + l.toUpperCase() + "\t" + names);
        }
    }
}
