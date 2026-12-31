// Date: 2026-12-30
// Issue: realmarcin/MAK #197, #198
// Purpose: Runs the main method of a MAK tool, and then ends R and the JVM.
//          BootBlocks, ScoreMergedPairs and TreeMergeMembers do not end by themselves after their work.
//          The criterion of ScoreMergedPairs is fixed in its source, so a label can be given here.
// Inputs:  the class, the label of the criterion or -, the arguments of the tool
// Outputs: those of the tool. Exit status 0 after the work, 3 when main ends with an exception; the
//          tool can end the JVM itself
// Usage:   java -cp CLASSES:MAK_JAR:JRI.jar Issue184Ends CLASS LABEL ARGUMENT...
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.util.Arrays;
import org.rosuda.JRI.Rengine;

public class Issue184Ends {
    public static void main(String[] args) throws Exception {
        int status = 0;
        Class<?> tool = Class.forName(args[0]);
        Method main = tool.getDeclaredMethod("main", String[].class);
        main.setAccessible(true);
        try {
            if (!args[1].equals("-")) tool.getField("CRITlabels").set(null, new String[]{args[1]});
            main.invoke(null, (Object) Arrays.copyOfRange(args, 2, args.length));
        } catch (InvocationTargetException e) {
            e.getCause().printStackTrace();
            status = 3;
        }
        System.out.flush();
        if (Rengine.getMainEngine() != null) Rengine.getMainEngine().end();
        System.exit(status);
    }
}
