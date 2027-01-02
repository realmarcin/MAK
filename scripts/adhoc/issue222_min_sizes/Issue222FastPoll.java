// Date: 2027-01-02
// Issue: realmarcin/MAK #254 and #255
// Purpose: runs a MAKflow class as its main would, but waits 20 ms instead of 1 or 5 minutes between two looks at
//          the queue of the cluster. The two waits are constants of the class, so they are changed while it is loaded.
// Usage:   java Issue222FastPoll DataMining.MAKflow_Cori_SLURM_v3 -parameters flow.txt
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.nio.ByteBuffer;
import java.net.URL;
import java.net.URLClassLoader;

public class Issue222FastPoll {
    public static void main(String[] args) throws Exception {
        String[] path = System.getProperty("java.class.path").split(File.pathSeparator);
        URL[] urls = new URL[path.length];
        for (int i = 0; i < path.length; i++)
            urls[i] = new File(path[i]).toURI().toURL();
        ClassLoader loader = new URLClassLoader(urls, Issue222FastPoll.class.getClassLoader()) {
            @Override
            protected Class<?> loadClass(String name, boolean resolve) throws ClassNotFoundException {
                if (!name.startsWith("DataMining.") && !name.startsWith("util.") && !name.startsWith("mathy."))
                    return super.loadClass(name, resolve);
                synchronized (getClassLoadingLock(name)) {
                    Class<?> c = findLoadedClass(name);
                    if (c != null)
                        return c;
                    try (InputStream in = getResourceAsStream(name.replace('.', '/') + ".class")) {
                        if (in == null)
                            throw new ClassNotFoundException(name);
                        byte[] b = in.readAllBytes();
                        if (name.startsWith("DataMining.MAKflow"))
                            hurry(b);
                        return defineClass(name, b, 0, b.length);
                    } catch (IOException e) {
                        throw new ClassNotFoundException(name, e);
                    }
                }
            }
        };
        String[] rest = new String[args.length - 1];
        System.arraycopy(args, 1, rest, 0, rest.length);
        loader.loadClass(args[0]).getMethod("main", String[].class).invoke(null, (Object) rest);
    }

    /** Changes the long constants 300000 and 60000 (tag 5 in the constant pool) to 20 */
    private static void hurry(byte[] b) {
        ByteBuffer buffer = ByteBuffer.wrap(b);
        for (int i = 0; i + 9 <= b.length; i++)
            if (b[i] == 5 && (buffer.getLong(i + 1) == 300000L || buffer.getLong(i + 1) == 60000L))
                buffer.putLong(i + 1, 20L);
    }
}
