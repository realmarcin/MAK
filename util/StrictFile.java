package util;

import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.security.MessageDigest;

/**
 * Writes a text file so that its final name never holds a partial file. The text goes to a
 * temporary file in the directory of the target, every error of the write and of the close is
 * thrown, the size of the temporary file is compared with what was written, and only then is
 * the file renamed to its final name.
 * <p/>
 * TextFile.write and DelimFile.write print an IOException and return, so their caller cannot
 * tell a file that was written from one that was not. They are left as they are. Here every
 * failure is an IOException whose message starts with the step that failed (open, write,
 * close, check, rename or delete) and the file it failed on, and the caller decides what the
 * failure means.
 * <p/>
 * The text is encoded as TextFile.write encodes it, with the default charset, so a caller that
 * moves from there to here writes the same bytes.
 * <p/>
 * write does the steps for one file. A caller that owes several files and wants all or none of
 * them under their final names can write every temporary file first (writePart), check every
 * target (checkTarget), and rename last (rename).
 * <p/>
 * The temporary name. A process that fails removes its temporary file; one that is killed can
 * leave it behind, and a program that collects the files of a directory by a part of their
 * names would then take it. The caller knows what reads its directory, so it can give the
 * temporary file itself, with a name no such reader matches. A caller that gives none gets
 * partName, which keeps the final name and ends it in .part.
 */
public final class StrictFile {

    /*The end of every temporary name partName makes.*/
    public final static String PART = ".part";
    /*The longest file name, in bytes of UTF-8, that the common file systems take.*/
    public final static int MAX_FILE_NAME = 255;

    private StrictFile() {
    }

    /**
     * Writes text to path through the temporary file partName(path).
     *
     * @param text
     * @param path
     * @throws IOException as write(text, path, part)
     */
    public final static void write(String text, String path) throws IOException {
        write(text, path, partName(path));
    }

    /**
     * Writes text to path: to the temporary file first, then renamed. When this returns, path
     * is a regular file that holds the whole text. When it throws, path is as it was before
     * the call (absent, or the older file) and the temporary file is removed; if it could not
     * be removed, the message says that too.
     *
     * @param text
     * @param path
     * @param part the temporary file, in the directory of path so that the rename stays
     *             inside one file system
     * @throws IOException when the file could not be written, checked or renamed; its message
     *                     names the step and the file
     */
    public final static void write(String text, String path, String part) throws IOException {
        File temp = null;
        try {
            temp = writePart(text, path, part);
            checkTarget(path);
            rename(temp, path);
        } catch (IOException e) {
            //writePart removes what it wrote; this covers a failed check or rename
            File left = temp != null ? temp : null;
            if (left != null && left.isFile() && !left.delete())
                throw new IOException(e.getMessage() + "; delete " + left.getPath() + ": the temporary file could not be removed", e);
            throw e;
        }
    }

    /**
     * Writes text to the temporary file partName(path).
     *
     * @param text
     * @param path
     * @return the temporary file, complete
     * @throws IOException as writePart(text, path, part)
     */
    public final static File writePart(String text, String path) throws IOException {
        return writePart(text, path, partName(path));
    }

    /**
     * Writes text to a temporary file and checks it. An older file of the same name, left by a
     * process that was killed, is replaced.
     *
     * @param text
     * @param path the final path; nothing is written there
     * @param part the temporary file
     * @return the temporary file, complete
     * @throws IOException when it could not be opened, written, closed or checked; what was
     *                     written is then removed
     */
    public final static File writePart(String text, String path, String part) throws IOException {
        File temp = new File(part);
        if (text == null)
            throw new IOException("write " + part + ": there is no text for " + path);
        if (temp.isDirectory())
            throw new IOException("open " + part + ": a directory is in the way of the temporary file");
        byte[] data = text.getBytes();
        FileOutputStream out = null;
        boolean done = false;
        try {
            try {
                out = new FileOutputStream(temp);
            } catch (IOException e) {
                throw failed("open", part, e);
            }
            try {
                out.write(data);
                out.flush();
            } catch (IOException e) {
                throw failed("write", part, e);
            }
            FileOutputStream closing = out;
            out = null;
            try {
                closing.close();
            } catch (IOException e) {
                throw failed("close", part, e);
            }
            if (!temp.isFile() || temp.length() != data.length)
                throw new IOException("check " + part + ": the temporary file holds " +
                        (temp.isFile() ? "" + temp.length() : "no") + " bytes of the " + data.length + " written");
            done = true;
        } finally {
            if (out != null) {
                try {
                    out.close();
                } catch (IOException e) {
                    //the first failure is the one that is thrown
                }
            }
            if (!done)
                remove(temp);
        }
        return temp;
    }

    /**
     * The target of a rename must be absent or a regular file, which the rename replaces.
     *
     * @param path
     * @throws IOException when something else is at path, a directory for example
     */
    public final static void checkTarget(String path) throws IOException {
        File target = new File(path);
        if (target.exists() && !target.isFile())
            throw new IOException("check " + path + ": it exists and is not a regular file" + (target.isDirectory() ? ": it is a directory" : ""));
    }

    /**
     * Renames a temporary file to its final path, in one step where the file system can. A
     * directory at the final path is refused here as well as in checkTarget, also an empty
     * one, which a move that replaces would take the place of.
     *
     * @param part
     * @param path
     * @throws IOException when the rename failed, or path is not a regular file afterwards
     */
    public final static void rename(File part, String path) throws IOException {
        File target = new File(path);
        String what = part.getPath() + " to " + path;
        if (target.isDirectory())
            throw new IOException("rename " + what + ": the target is a directory");
        if (target.exists() && !target.isFile())
            throw new IOException("rename " + what + ": the target exists and is not a regular file");
        try {
            try {
                Files.move(part.toPath(), target.toPath(), StandardCopyOption.ATOMIC_MOVE);
            } catch (AtomicMoveNotSupportedException e) {
                Files.move(part.toPath(), target.toPath(), StandardCopyOption.REPLACE_EXISTING);
            }
        } catch (IOException e) {
            throw failed("rename", what, e);
        }
        if (!target.isFile())
            throw new IOException("rename " + what + ": the target is not a regular file afterwards");
    }

    /**
     * Deletes a temporary file.
     *
     * @param part
     * @throws IOException when it is there and could not be deleted
     */
    public final static void delete(File part) throws IOException {
        if (part.isFile() && !part.delete())
            throw new IOException("delete " + part.getPath() + ": the temporary file could not be removed");
    }

    /**
     * Removes a temporary file, if it is one, after a failure that is already being reported.
     * It does not throw.
     *
     * @param part
     */
    public final static void remove(File part) {
        try {
            if (part != null)
                delete(part);
        } catch (Throwable e) {
            //the failure that led here is the one that is reported
        }
    }

    /**
     * @param step open, write, close or rename
     * @param file what the step was working on
     * @param e    what it threw
     * @return the failure with the step and the file in front
     */
    private final static IOException failed(String step, String file, IOException e) {
        return new IOException(step + " " + file + ": " + e, e);
    }

    /**
     * The path of the temporary file for a caller that gives none. It is in the directory of
     * the final path. Its name is the final name with .part in place of a closing .txt, or
     * with .part added when the name does not end in .txt, so nothing that collects files by a
     * name ending in .txt picks it up. A reader that takes every file whose name holds some
     * label would still take it: a caller with such a reader gives its own temporary file.
     * (The names x and x.txt share a temporary name; no caller writes both.)
     * <p/>
     * That name is one byte longer than a final name that ends in .txt. Where it would be
     * longer than MAX_FILE_NAME bytes, the name is cut between two characters and 16
     * hexadecimal digits of the SHA-256 digest of the whole final name are added, so the
     * temporary name fits wherever the final name fits and still belongs to one final name.
     *
     * @param path
     * @return
     */
    public final static String partName(String path) {
        File f = new File(path);
        String name = f.getName();
        String stem = name.endsWith(".txt") ? name.substring(0, name.length() - 4) : name;
        String temp = stem + PART;
        if (nameBytes(temp) > MAX_FILE_NAME) {
            String end = "-" + digest(name, 8) + PART;
            int room = MAX_FILE_NAME - nameBytes(end);
            int cut = 0, bytes = 0;
            while (cut < stem.length()) {
                int c = stem.codePointAt(cut);
                int n = c < 0x80 ? 1 : c < 0x800 ? 2 : c < 0x10000 ? 3 : 4;
                if (bytes + n > room)
                    break;
                bytes += n;
                cut += Character.charCount(c);
            }
            temp = stem.substring(0, cut) + end;
        }
        String parent = f.getParent();
        return parent == null ? temp : new File(parent, temp).getPath();
    }

    /**
     * @param name a file name, without its directory
     * @return its length in bytes of UTF-8, which is what the limit of a file system counts
     */
    public final static int nameBytes(String name) {
        return name.getBytes(StandardCharsets.UTF_8).length;
    }

    /**
     * @param text
     * @param bytes how many bytes of the digest, at most 32
     * @return that many bytes of the SHA-256 digest of the UTF-8 bytes of text, from its
     *         start, as hexadecimal digits in lower case: two digits for each byte
     */
    public final static String digest(String text, int bytes) {
        try {
            byte[] digest = MessageDigest.getInstance("SHA-256").digest(text.getBytes(StandardCharsets.UTF_8));
            StringBuffer hex = new StringBuffer();
            for (int a = 0; a < bytes; a++) {
                int v = digest[a] & 0xff;
                hex.append(v < 16 ? "0" : "").append(Integer.toHexString(v));
            }
            return hex.toString();
        } catch (java.security.NoSuchAlgorithmException e) {
            //every Java runtime has SHA-256
            throw new IllegalStateException("no SHA-256", e);
        }
    }
}
