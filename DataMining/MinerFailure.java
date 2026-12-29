package DataMining;

import org.rosuda.JRI.Rengine;

/**
 * Unchecked failure that ends a run. It carries the process exit code and what is needed to
 * report the failure on one line: the RUN_SEQUENCE stage and round, the step of the search,
 * the reason, the R call as sent, the block, R's own error text when there is one, the
 * starting block of the run, and where the report of the failure is.
 * <p/>
 * Only the commands catch it, in their main method: RunMiner, RunMinerFast and RunMinerSeries.
 * Describing a failure never replaces it: nothing here throws while it formats a block or a line.
 */
public class MinerFailure extends RuntimeException {

    /*Run completed and every required output was written.*/
    public final static int EXIT_OK = 0;
    /*Run failed: scoring, R, or an internal exception.*/
    public final static int EXIT_RUN_FAILED = 1;
    /*Bad input or usage.*/
    public final static int EXIT_BAD_INPUT = 2;
    /*A required output could not be written.*/
    public final static int EXIT_OUTPUT_FAILED = 3;

    public final int exit_code;
    public final String reason;
    /*The R call as sent, or null.*/
    public final String rcall;
    /*Gene and experiment indices in the form the output files use, or null.*/
    public final String block;
    /*R's own error text, or null.*/
    public final String rerror;
    /*Step of the search. Set once, by the miner, when the failure did not know it.*/
    private String stage;
    /*RUN_SEQUENCE stage and round. Set once, by the miner.*/
    private String sequence;
    /*Which starting block of how many the run was on, as "2 of 3". Set once, by the miner
    that was given a number; null for everything else.*/
    private String start;
    /*The report of the failure: the path of the file as it was written, "unwritable" when a
    report was tried and could not be written, null when none was tried. The miner sets the
    path before it builds the report, whose first line is this failure's line, and
    "unwritable" afterwards if the write failed.*/
    private String report;

    /*The value of the report field when a report was tried and could not be written.*/
    public final static String REPORT_UNWRITABLE = "unwritable";

    /*True for the failure made by undefinedTF: a TF score that is undefined.*/
    private boolean undefined_tf = false;

    /**
     * @param exit_code
     * @param stage
     * @param reason
     * @param rcall
     * @param block
     * @param rerror
     * @param cause
     */
    public MinerFailure(int exit_code, String stage, String reason, String rcall, String block,
                        String rerror, Throwable cause) {
        super(reason, cause);
        this.exit_code = exit_code;
        this.stage = stage;
        this.reason = reason;
        this.rcall = rcall;
        this.block = block;
        this.rerror = rerror;
    }

    /**
     * A TF score that is undefined: none of the genes of the block is in the TF map, or the
     * mean ranks give no finite score. It is a failure like every other score that cannot be
     * computed, and it carries a mark: where a miner scores a candidate of the search, it
     * passes such a candidate by and counts it, as it does with a candidate whose combined
     * score is not finite. For every other block, and in every tool, the failure ends the
     * run. The mark is not part of the failure line.
     *
     * @param reason
     * @param genes
     * @param exps
     * @return
     */
    public final static MinerFailure undefinedTF(String reason, int[] genes, int[] exps) {
        MinerFailure failure = new MinerFailure(EXIT_RUN_FAILED, null, reason, null, blockId(genes, exps), null, null);
        failure.undefined_tf = true;
        return failure;
    }

    /**
     * @return true for the failure of a TF score that is undefined (undefinedTF)
     */
    public boolean isUndefinedTF() {
        return undefined_tf;
    }

    /**
     * A failed or malformed score.
     *
     * @param reason
     * @param rcall  the R call as sent, or null
     * @param genes
     * @param exps
     * @param rerror R's own error text, or null
     * @param cause  or null
     * @return
     */
    public final static MinerFailure score(String reason, String rcall, int[] genes, int[] exps,
                                           String rerror, Throwable cause) {
        return new MinerFailure(EXIT_RUN_FAILED, null, reason, rcall, blockId(genes, exps), rerror, cause);
    }

    /**
     * A file the run owes that could not be written, or a failure report in the way that could
     * not be removed. The exit code is EXIT_OUTPUT_FAILED. The failure names no block and no R
     * call: the search is over when the outputs are written. It must be built as a
     * MinerFailure where it happens, because from gives code 1 to everything else.
     *
     * @param stage
     * @param reason names the final file and holds the message of the writer
     * @param cause  or null
     * @return
     */
    public final static MinerFailure output(String stage, String reason, Throwable cause) {
        return new MinerFailure(EXIT_OUTPUT_FAILED, stage, reason, null, null, null, cause);
    }

    /**
     * A structurally valid score whose combined value is not finite, for a block that must have one.
     *
     * @param what
     * @param value
     * @param rcall the R call that scored the block
     * @param genes
     * @param exps
     * @return
     */
    public final static MinerFailure undefined(String what, double value, String rcall, int[] genes, int[] exps) {
        return new MinerFailure(EXIT_RUN_FAILED, null, "the " + what + " is undefined (" + value + ")",
                rcall, blockId(genes, exps), null, null);
    }

    /**
     * Turns anything thrown by a run into a failure with exit code 1. A MinerFailure is
     * returned unchanged, apart from its stage and sequence when it has none.
     *
     * @param e
     * @param sequence RUN_SEQUENCE stage and round, or null
     * @param stage    step of the search
     * @param rcall    the R call in progress, used when e is not a MinerFailure, or null
     * @param genes    the block being worked on, used when e is not a MinerFailure
     * @param exps
     * @return
     */
    public final static MinerFailure from(Throwable e, String sequence, String stage, String rcall, int[] genes, int[] exps) {
        MinerFailure f;
        if (e instanceof MinerFailure) {
            f = (MinerFailure) e;
            if (f.stage == null)
                f.stage = stage;
        } else {
            f = new MinerFailure(EXIT_RUN_FAILED, stage, describe(e), rcall, blockId(genes, exps), null, e);
        }
        if (f.sequence == null)
            f.sequence = sequence;
        return f;
    }

    /**
     * @param v
     * @return true if v is neither NaN nor infinite
     */
    public final static boolean finite(double v) {
        return !Double.isNaN(v) && !Double.isInfinite(v);
    }

    /**
     * @return
     */
    public String getStage() {
        return stage;
    }

    /**
     * @return
     */
    public String getSequence() {
        return sequence;
    }

    /**
     * @return which starting block of how many, as "2 of 3", or null
     */
    public String getStart() {
        return start;
    }

    /**
     * Sets the starting block the run was on. It is set once, like the stage and the sequence:
     * a later call does not change it.
     *
     * @param start as "2 of 3", or null
     */
    public void setStart(String start) {
        if (this.start == null)
            this.start = start;
    }

    /**
     * @return the path of the report of this failure, REPORT_UNWRITABLE, or null when no
     *         report was tried
     */
    public String getReport() {
        return report;
    }

    /**
     * Says where the report of this failure is. It may be set twice: to the path before the
     * report is built, and to REPORT_UNWRITABLE if the write then fails.
     *
     * @param report
     */
    public void setReport(String report) {
        this.report = report;
    }

    /**
     * The failure on one line, in a fixed format:
     * MAK FAILED exit=CODE; sequence=...; stage=...; reason=...; call=...; block=...; R error=...; start=...; report=...
     * sequence is the RUN_SEQUENCE stage and round, stage is the step of the search, start is
     * the starting block of the run as "2 of 3", and report is the path of the report of the
     * failure, "unwritable" when it could not be written, or "none" when none was tried. A
     * missing field reads "none". No value holds a semicolon (flat), so the line splits at
     * "; " into exactly nine parts.
     *
     * @return
     */
    public String line() {
        try {
            return "MAK FAILED exit=" + exit_code + "; sequence=" + flat(sequence) + "; stage=" + flat(stage) +
                    "; reason=" + flat(reason) +
                    "; call=" + flat(rcall) + "; block=" + flat(block) + "; R error=" + flat(rerror) +
                    "; start=" + flat(start) + "; report=" + flat(report);
        } catch (Throwable e) {
            return minimalLine(exit_code);
        }
    }

    /**
     * The line used when a failure cannot be described: the fixed format with every field "none".
     *
     * @param code
     * @return
     */
    private final static String minimalLine(int code) {
        return "MAK FAILED exit=" + code + "; sequence=none; stage=none; reason=none; call=none; block=none; R error=none; start=none; report=none";
    }

    /**
     * Ends a command after something escaped it: one failure line on standard error, the stack
     * trace on standard output unless the search already printed it, R ended, and the process
     * exit code of the failure. The R thread would otherwise keep the process alive after the
     * main thread has ended. Printing the stack trace cannot stop the line, ending R or the exit.
     * This method does not return.
     *
     * @param t what escaped
     */
    public final static void exitProcess(Throwable t) {
        int code = EXIT_RUN_FAILED;
        try {
            String line = minimalLine(code);
            MinerFailure failure = null;
            try {
                failure = from(t, null, "outside the search", null, null, null);
                code = failure.exit_code;
                line = failure.line();
            } catch (Throwable e) {
                //the minimal line stands
            }
            System.err.println(line);
            try {
                if (failure != t)
                    t.printStackTrace(System.out);
            } catch (Throwable e) {
                //the line has been printed
            }
        } finally {
            try {
                //a search runs inside a constructor, so R is reached through the engine itself
                Rengine engine = Rengine.getMainEngine();
                if (engine != null)
                    engine.end();
            } finally {
                System.exit(code);
            }
        }
    }

    /**
     * @param e
     * @return e as text, or its class name if it cannot describe itself; the text "null" when
     *         there is no throwable. Used wherever a throwable is put into a failure line or a
     *         report.
     */
    public final static String describe(Throwable e) {
        if (e == null)
            return "null";
        try {
            return e.toString();
        } catch (Throwable e2) {
            return e.getClass().getName();
        }
    }

    /**
     * The block in the form the output files use. An empty or missing list of genes or
     * experiments gives an empty side, for example 1,2/ for two genes and no experiment.
     *
     * @param genes
     * @param exps
     * @return
     */
    private final static String blockId(int[] genes, int[] exps) {
        if (genes == null && exps == null)
            return null;
        return ids(genes) + "/" + ids(exps);
    }

    /**
     * @param a
     * @return the values separated by commas; an empty string for a missing or empty array
     */
    private final static String ids(int[] a) {
        StringBuffer sb = new StringBuffer();
        for (int i = 0; a != null && i < a.length; i++) {
            if (i > 0)
                sb.append(",");
            sb.append(a[i]);
        }
        return sb.toString();
    }

    /**
     * @param s
     * @return s on one line and with a comma for every semicolon, or "none". The semicolon
     *         separates the fields of the line, so a value must not hold one: R's text, a
     *         reason or a path that has one reads with a comma in the line. The failure
     *         report of a miner has R's text unchanged.
     */
    private final static String flat(String s) {
        if (s == null)
            return "none";
        String t = s.replace('\n', ' ').replace('\r', ' ').replace('\t', ' ').replace(';', ',').trim();
        return t.length() == 0 ? "none" : t;
    }
}
