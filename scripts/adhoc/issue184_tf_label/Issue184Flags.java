// Date: 2026-12-30
// Issue: realmarcin/MAK #184
// Purpose: Says for every criterion label whether the parameters of a run include the TF score in the
//          full and in the preliminary criterion, with and without a TF map, through every way that
//          makes the two criteria: the reader of a run, the reader for templates, the copy, and
//          setCrit, which CreateParamSet uses.
// Inputs:  a parameter file and a TF map; the numbers of a label with MAXTF and one without
// Outputs: standard output: lines FLAG way map full pre fullHasTF preHasTF
// Usage:   java -cp CLASSES:MAK_JAR:JRI.jar Issue184Flags PARAMETERS MAP WITH WITHOUT
import DataMining.MINER_STATIC;
import DataMining.Parameters;

import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.ArrayList;

public class Issue184Flags {
    static void say(String way, String map, int full, int pre, Parameters p) {
        System.out.println("FLAG " + way + " " + map + " " + full + " " + pre + " " + p.crit.isTFCrit + " " + p.precrit.isTFCrit);
    }

    static ArrayList<String> lines(String file, String map, int full, int pre) throws Exception {
        ArrayList<String> r = new ArrayList<String>();
        for (String l : Files.readAllLines(Paths.get(file))) {
            if (l.startsWith("CRIT_TYPE_INDEX")) l = "CRIT_TYPE_INDEX = " + full + " #";
            if (l.startsWith("PRECRIT_TYPE_INDEX")) l = "PRECRIT_TYPE_INDEX = " + pre + " #";
            if (l.startsWith("DEBUG")) l = "DEBUG = -1 #";
            if (l.startsWith("TFTARGETMAP_PATH") && map != null) l = "TFTARGETMAP_PATH = " + map + " #";
            r.add(l);
        }
        if (map != null) {
            r.add("MEANTF_PATH = m.txt #");
            r.add("SDTF_PATH = s_halfIQR.txt #");
        }
        return r;
    }

    public static void main(String[] args) throws Exception {
        int with = Integer.parseInt(args[2]), without = Integer.parseInt(args[3]);
        for (int k = 1; k <= MINER_STATIC.CRIT_LABELS.length; k++)
            for (int[] pair : new int[][]{{k, with}, {k, without}, {with, k}, {without, k}})
                for (String map : new String[]{args[1], null}) {
                    String m = map == null ? "no-map" : "map";
                    Parameters run = new Parameters(), template = new Parameters();
                    run.read(lines(args[0], map, pair[0], pair[1]), "/");
                    say("run", m, pair[0], pair[1], run);
                    say("copy", m, pair[0], pair[1], new Parameters(run));
                    template.read(lines(args[0], map, pair[0], pair[1]), "/", true);
                    say("template", m, pair[0], pair[1], template);
                    template.PRECRIT_TYPE_INDEX = pair[1];
                    template.setCrit(pair[0], false);
                    say("setCrit", m, pair[0], pair[1], template);
                    template.setCrit(pair[0], true);
                    say("setCrit-full", m, pair[0], pair[0], template);
                }
    }
}
