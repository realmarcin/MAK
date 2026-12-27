// Date: 2026-12-26, extended 2026-12-27
// Issue: realmarcin/MAK #56 (the scoring and merge tools must end when a score fails), and
//        the review findings #90 and #91.
// Purpose: Starts one MAK command-line tool in this JVM by calling its main method, and
//        reports when the JVM shuts down whether R had been told to end and how many scores R
//        had been asked for. The tools are run
//        through this class only so that a test can see that: nothing else is changed, and
//        an exception that escapes the tool's main method escapes this one too. BootBlocks is
//        not a public class, so its main method is made accessible first.
// Inputs: the name of the class to run, then its arguments.
// Outputs: what the tool prints, and one line on standard output at shutdown:
//        ISSUE56 EXIT HOOK engine=present alive=false   R was ended (Rengine.end was called)
//        ISSUE56 EXIT HOOK engine=present alive=true    the JVM exits with R not ended
//        ISSUE56 EXIT HOOK engine=absent                R was never started
//        and then one more line when R was started:
//        ISSUE56 EXIT HOOK evaluations=N   the evaluations of Critp.final that R had made when
//                                          the process ended, as counted by the R methods file
//                                          of the tests (inject_miner.R keeps the count)
//        A process that is killed prints no such lines.
// Usage: java -cp TEST_CLASSES:MAK_JAR:JRI.jar DataMining.Issue56Launch CLASS [ARGS...]
//        Run it through issue56_run_tests.sh in this directory.
package DataMining;

import org.rosuda.JRI.Rengine;

import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;

public class Issue56Launch {

    public static void main(String[] args) throws Throwable {
        if (args.length < 1) {
            System.err.println("usage: Issue56Launch CLASS [ARGS...]");
            System.exit(64);
        }
        Runtime.getRuntime().addShutdownHook(new Thread() {
            public void run() {
                System.out.println(engineState());
                System.out.flush();
                String made = evaluations();
                if (made != null) {
                    System.out.println(made);
                    System.out.flush();
                }
            }
        });
        Method main = Class.forName(args[0]).getDeclaredMethod("main", String[].class);
        main.setAccessible(true);
        String[] rest = new String[args.length - 1];
        System.arraycopy(args, 1, rest, 0, rest.length);
        try {
            main.invoke(null, (Object) rest);
        } catch (InvocationTargetException e) {
            throw e.getCause();
        }
    }

    /* Asks R how often the wrapper of Critp.final in the R methods file of the tests was called.
       Rengine.end() only stops the engine's own thread, so R still answers afterwards. The
       state line has been printed before this is tried. */
    static String evaluations() {
        try {
            Rengine engine = Rengine.getMainEngine();
            if (engine == null)
                return null;
            org.rosuda.JRI.REXP x = engine.eval("if (exists(\"issue11\")) as.integer(issue11$calls) else -1L");
            return "ISSUE56 EXIT HOOK evaluations=" + (x == null ? "unknown (R gave no answer)" : String.valueOf(x.asIntArray()[0]));
        } catch (Throwable t) {
            return "ISSUE56 EXIT HOOK evaluations=unknown " + t;
        }
    }

    /* Rengine.end() clears the engine's field "alive" before it returns. */
    static String engineState() {
        try {
            Rengine engine = Rengine.getMainEngine();
            if (engine == null)
                return "ISSUE56 EXIT HOOK engine=absent";
            Field alive = Rengine.class.getDeclaredField("alive");
            alive.setAccessible(true);
            return "ISSUE56 EXIT HOOK engine=present alive=" + alive.getBoolean(engine);
        } catch (Throwable t) {
            return "ISSUE56 EXIT HOOK unknown " + t;
        }
    }
}
