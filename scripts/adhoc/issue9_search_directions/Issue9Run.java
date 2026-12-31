// Date: 2026-12-31
// Issue: realmarcin/MAK #9, #30, #66, #67, #69 and #72 (the directions, the limits and the end of a search).
// Purpose: start Miner or MinerFast on a parameter file, with a walltime if one is given. RunMiner takes no
//          walltime, and no class of MAK starts MinerFast, so the tests need a start of their own.
// Usage:   java Issue9Run Miner|MinerFast PARAMETER_FILE WALLTIME_SECONDS   (0: no walltime)
import DataMining.RunMinerBack;
import DataMining.RunMinerBackFast;

import java.lang.reflect.Field;

public class Issue9Run {

    public static void main(String[] args) throws Exception {
        if (args.length != 3 || !(args[0].equals("Miner") || args[0].equals("MinerFast"))) {
            System.out.println("syntax: java Issue9Run Miner|MinerFast <parameter file> <walltime in seconds>");
            System.exit(2);
        }
        boolean fast = args[0].equals("MinerFast");
        try {
            // built without running, so that the walltime can be set first
            Object back = fast ? new RunMinerBackFast(args[1], util.Program.initSystemResources(), 0, false)
                    : new RunMinerBack(args[1], util.Program.initSystemResources(), 0, false);
            Field walltime = back.getClass().getDeclaredField("walltime");
            walltime.setAccessible(true);
            walltime.setInt(back, Integer.parseInt(args[2]));
            if (fast)
                ((RunMinerBackFast) back).run();
            else
                ((RunMinerBack) back).run();
            Object miner = fast ? ((RunMinerBackFast) back).mi : ((RunMinerBack) back).mi;
            System.out.println("ISSUE9 MINER " + miner.getClass().getName());
            System.out.flush();
        } catch (Throwable t) {
            t.printStackTrace(System.out);
            System.out.flush();
            Runtime.getRuntime().halt(1);
        }
        Runtime.getRuntime().halt(0);
    }
}
