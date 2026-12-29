/*
 * Date: 2026-12-28
 * Issue: realmarcin/MAK #98 (the TF helper never ends the process with status 0 and never returns
 *        a made-up score).
 * Purpose: Runs MinerFast itself on a parameter file, the way the command RunMiner runs Miner.
 * The command RunMinerFast builds RunMinerBack in every constructor and so runs Miner (issue 45);
 * the only way to MinerFast is RunMinerBackFast, which this class builds and runs. It prints
 * the class of the miner that ran, so that a test can show that it was MinerFast, and ends the
 * process the way the commands do: through MinerFailure.exitProcess where the jar has it, and
 * otherwise by printing the exception and leaving with status 1. It is the class of the
 * issue 54 tests under the name of this suite.
 * Usage: java Issue98FastRun -param <parameter file> -debug 0
 * Inputs: the parameter file. Outputs: the files of the run, in its output directory.
 */

import DataMining.RunMinerBackFast;

public class Issue98FastRun {

    static void miner(RunMinerBackFast back) {
        System.out.println("ISSUE98 MINER " + (back == null || back.mi == null ? "none" : back.mi.getClass().getName()));
        System.out.flush();
    }

    public static void main(String[] args) {
        if (args.length != 4 || !args[0].equals("-param") || !args[2].equals("-debug")) {
            System.out.println("syntax: java Issue98FastRun -param <parameter file> -debug 0");
            System.exit(2);
        }
        RunMinerBackFast back = null;
        try {
            // built without running, so that the miner can be named also when its run fails
            back = new RunMinerBackFast(args[1], util.Program.initSystemResources(), Integer.parseInt(args[3]), false);
            back.run();
        } catch (Throwable t) {
            miner(back);
            try {
                Class.forName("DataMining.MinerFailure").getMethod("exitProcess", Throwable.class).invoke(null, t);
            } catch (Throwable none) {
                // a jar without the exit path
            }
            t.printStackTrace();
            System.exit(1);
        }
        miner(back);
        back.irv.Rengine.end();
        System.exit(0);
    }
}
