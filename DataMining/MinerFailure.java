package DataMining;

import util.MoreArray;

/**
 * Unchecked failure that ends a run. It carries the process exit code and what is needed to
 * report the failure on one line: the RUN_SEQUENCE stage and round, the step of the search,
 * the reason, the R call as sent, the block, and R's own error text when there is one.
 * <p/>
 * Only RunMiner.main and RunMinerFast.main catch it.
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
            f = new MinerFailure(EXIT_RUN_FAILED, stage, e.toString(), rcall, blockId(genes, exps), null, e);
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
     * The failure on one line, in a fixed format:
     * MAK FAILED exit=CODE; sequence=...; stage=...; reason=...; call=...; block=...; R error=...
     * sequence is the RUN_SEQUENCE stage and round, stage is the step of the search. A missing
     * field reads "none".
     *
     * @return
     */
    public String line() {
        return "MAK FAILED exit=" + exit_code + "; sequence=" + flat(sequence) + "; stage=" + flat(stage) +
                "; reason=" + flat(reason) +
                "; call=" + flat(rcall) + "; block=" + flat(block) + "; R error=" + flat(rerror);
    }

    /**
     * @param genes
     * @param exps
     * @return
     */
    private final static String blockId(int[] genes, int[] exps) {
        if (genes == null && exps == null)
            return null;
        return (genes == null ? "" : MoreArray.toString(genes, ",")) + "/" +
                (exps == null ? "" : MoreArray.toString(exps, ","));
    }

    /**
     * @param s
     * @return s on one line, or "none"
     */
    private final static String flat(String s) {
        if (s == null)
            return "none";
        String t = s.replace('\n', ' ').replace('\r', ' ').replace('\t', ' ').trim();
        return t.length() == 0 ? "none" : t;
    }
}
