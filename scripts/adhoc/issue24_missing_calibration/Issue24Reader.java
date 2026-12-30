// Date: 2026-12-30
// Issue: realmarcin/MAK #186
// Purpose: Reads parameter files as the programs do, in the two ways that no command line reaches:
//          one Parameters object for two files, and the constructors of the miners that take a block.
// Inputs:  twice FILE FILE (the first cannot be read), or RunMiner|RunMinerFast FILE
// Outputs: standard output: a line REFUSED when the first file is refused; then the failure line and
//          the exit status of the program itself
// Usage:   java -cp CLASSES:MAK_JAR:JRI.jar Issue24Reader twice BAD MISSING
import DataMining.MinerFailure;
import DataMining.Parameters;
import DataMining.RunMiner;
import DataMining.RunMinerFast;
import DataMining.ValueBlock;

public class Issue24Reader {
    public static void main(String[] args) {
        try {
            if (args[0].equals("twice")) {
                Parameters p = new Parameters();
                try {
                    p.read(args[1]);
                } catch (RuntimeException e) {
                    System.out.println("REFUSED " + e);
                }
                Parameters.class.getMethod("readOrExit", String.class).invoke(p, args[2]); //master has no such method
            } else if (args[0].equals("RunMiner"))
                new RunMiner(new ValueBlock(), args[1]);
            else
                new RunMinerFast(new ValueBlock(), args[1]);
            System.exit(0);
        } catch (Throwable t) {
            System.out.flush();
            MinerFailure.exitProcess(t);
        }
    }
}
