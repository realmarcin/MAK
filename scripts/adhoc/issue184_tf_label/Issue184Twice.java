// Date: 2026-12-30
// Issue: realmarcin/MAK #184
// Purpose: One miner object that reads a second parameter file and runs again, as TestMiner does. The
//          data of the first file stay loaded.
// Inputs:  two parameter files
// Outputs: those of the two runs, and a line SECOND on standard output between them
// Usage:   java -cp CLASSES:MAK_JAR:JRI.jar Issue184Twice FIRST SECOND
import DataMining.MinerFailure;
import DataMining.RunMinerBack;

public class Issue184Twice {
    public static void main(String[] args) {
        try {
            RunMinerBack b = new RunMinerBack(args[0], util.Program.initSystemResources());
            System.out.println("SECOND");
            b.updateParameters(args[1]);
            b.run();
            System.out.flush();
            b.irv.Rengine.end();
            System.exit(0);
        } catch (Throwable t) {
            System.out.flush();
            MinerFailure.exitProcess(t);
        }
    }
}
