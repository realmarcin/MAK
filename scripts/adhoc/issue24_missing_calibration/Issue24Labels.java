// Date: 2026-12-30
// Issue: realmarcin/MAK #24, #20
// Purpose: Prints what class Criterion makes of every label: one line per label and value of
//          USE_MEAN, with every field of the class. Two jars are compared by these lines.
// Inputs:  none
// Outputs: standard output
// Usage:   java -cp CLASSES:MAK_JAR:JRI.jar Issue24Labels
import DataMining.Criterion;
import DataMining.MINER_STATIC;

import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.util.Arrays;

public class Issue24Labels {
    public static void main(String[] args) throws Exception {
        for (int i = 1; i <= MINER_STATIC.CRIT_LABELS.length; i++)
            for (boolean mean : new boolean[]{false, true}) {
                Criterion c = new Criterion(i, mean, true, new int[]{0, 0, 0}, false, null, true, false, false);
                StringBuilder sb = new StringBuilder("LABEL " + i + " " + MINER_STATIC.CRIT_LABELS[i - 1] + " USE_MEAN=" + mean);
                for (Field f : Criterion.class.getDeclaredFields()) {
                    if (Modifier.isStatic(f.getModifiers()))
                        continue;
                    f.setAccessible(true);
                    Object v = f.get(c);
                    sb.append(" ").append(f.getName()).append("=").append(v instanceof boolean[] ? Arrays.toString((boolean[]) v).replace(" ", "") :
                            v instanceof int[] ? Arrays.toString((int[]) v).replace(" ", "") : v);
                }
                System.out.println(sb);
            }
    }
}
