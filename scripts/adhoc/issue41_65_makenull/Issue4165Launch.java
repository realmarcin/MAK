// Date: 2026-12-27
// Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score).
// Purpose: Starts DataMining.MakeNull in this JVM by calling its main method, and reports when
//        the JVM shuts down whether R had been told to end. MakeNull is run through this
//        class only so that a test can see that: nothing else is changed, and an exception
//        that escapes MakeNull's main method escapes this one too.
// Inputs: the arguments of MakeNull.
// Outputs: what MakeNull prints, and one line on standard output at shutdown:
//        MAKENULL TEST EXIT HOOK engine=present alive=false   R was ended (Rengine.end was called)
//        MAKENULL TEST EXIT HOOK engine=present alive=true    the JVM exits with R not ended
//        MAKENULL TEST EXIT HOOK engine=absent                R was never started
//        A process that is killed prints no such line.
// Usage: java -cp TEST_CLASSES:MAK_JAR:JRI.jar Issue4165Launch [ARGS...]
//        Issue4165MakeNullRuns does this for every run.

import DataMining.MakeNull;
import org.rosuda.JRI.Rengine;

import java.lang.reflect.Field;

public class Issue4165Launch {

    public static void main(String[] args) {
        Runtime.getRuntime().addShutdownHook(new Thread() {
            public void run() {
                System.out.println(engineState());
                System.out.flush();
            }
        });
        MakeNull.main(args);
    }

    /* Rengine.end() clears the engine's field "alive" before it returns. */
    static String engineState() {
        try {
            Rengine engine = Rengine.getMainEngine();
            if (engine == null)
                return "MAKENULL TEST EXIT HOOK engine=absent";
            Field alive = Rengine.class.getDeclaredField("alive");
            alive.setAccessible(true);
            return "MAKENULL TEST EXIT HOOK engine=present alive=" + alive.getBoolean(engine);
        } catch (Throwable t) {
            return "MAKENULL TEST EXIT HOOK unknown " + t;
        }
    }
}
