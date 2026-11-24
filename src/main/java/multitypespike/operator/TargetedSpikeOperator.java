package multitypespike.operator;

import java.util.ArrayList;
import java.util.List;

import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.inference.Operator;
import beast.base.inference.StateNode;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.inference.parameter.RealVectorParam;
import beast.base.util.Randomizer;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import multitypespike.distribution.BranchSpikePrior;

@Description("Operator that draws and proposes new spike values on a branch directly from the prior.")
public class TargetedSpikeOperator extends Operator {

    public final Input<RealVectorParam<? extends NonNegativeReal>> spikesInput = new Input<>("spikes",
            "spikes associated with each branch", Input.Validate.REQUIRED);

    public final Input<BranchSpikePrior> branchSpikePriorInput = new Input<>("branchSpikePrior",
            "The prior distribution that calculates the expected number of hidden events.", Input.Validate.REQUIRED);

    public final Input<Tree> treeInput = new Input<>("tree", "tree input.", Input.Validate.REQUIRED);

    private int nTypes;

    @Override
    public void initAndValidate() {
    }

    @Override
    public double proposal() {
        // resolved on first use, once the spike prior has been set up
        if (nTypes == 0) nTypes = branchSpikePriorInput.get().nTypes;

        final RealVectorParam<? extends NonNegativeReal> spikes = spikesInput.get();
        final BranchSpikePrior prior = branchSpikePriorInput.get();

        // Choose a random node
        int nodeNr = Randomizer.nextInt(treeInput.get().getNodeCount());
        Node node = treeInput.get().getNode(nodeNr);

        // Extract old values and fetch shapes
        double[] sOld = new double[nTypes];
        double[] sNew = new double[nTypes];
        double[] shapes = new double[nTypes];
        for (int i = 0; i < nTypes; i++) {
            sOld[i] = spikes.get(nodeNr * nTypes + i);
            shapes[i] = prior.getSpikeShape(i);
        }

        // Handle root/direct ancestor nodes
        if (node.isRoot() || node.isDirectAncestor()) {
            double logQOld = 0.0;
            double logQNew = 0.0;
            for (int i = 0; i < nTypes; i++) {
                // Draw from the Gamma(2, scale 0.5) pseudo-prior; Randomizer.nextGamma takes a rate
                sNew[i] = Randomizer.nextGamma(2.0, 2.0);
                if (sNew[i] == 0.0) sNew[i] = 1e-15;
                spikes.set(nodeNr * nTypes + i, sNew[i]);

                logQOld += BranchSpikePrior.logSpikeDensity(sOld[i], 1, 2.0);
                logQNew += BranchSpikePrior.logSpikeDensity(sNew[i], 1, 2.0);
            }
            return logQOld - logQNew;
        }

        // Block sample from the exact joint prior
        double[] expHidden = new double[nTypes];
        double[] piVals = new double[nTypes];
        boolean hasFakeParent = node.getParent().isFake();

        for (int i = 0; i < nTypes; i++) {
            expHidden[i] = prior.getExpectedHiddenEvents(nodeNr, i);
            if (nTypes == 1) {
                piVals[i] = 1.0;
            } else {
                piVals[i] = prior.getPiVals(nodeNr, i);
            }
        }

        // Joint categorical sample the type of the observed speciation event
        int obsEventType = -1;
        if (!hasFakeParent) {
            double u = Randomizer.nextDouble();
            double cumsum = 0.0;
            for (int i = 0; i < nTypes; i++) {
                cumsum += Math.max(piVals[i], 0.0);
                if (u <= cumsum) {
                    obsEventType = i;
                    break;
                }
            }
            if (obsEventType == -1) obsEventType = nTypes - 1;
        }

        // Draw new continuous values for all types
        for (int i = 0; i < nTypes; i++) {
            int obsEvent = (i == obsEventType) ? 1 : 0;
            int k = (int) Randomizer.nextPoisson(expHidden[i]);
            int nSpikes = k + obsEvent;

            if (nSpikes == 0) {
                sNew[i] = 0.0;
            } else {
                sNew[i] = Randomizer.nextGamma(shapes[i] * nSpikes, shapes[i]);
                if (sNew[i] == 0.0) sNew[i] = 1e-15;
            }
            spikes.set(nodeNr * nTypes + i, sNew[i]);
        }

        // Calculate Hastings Ratio matching the joint node prior
        // Since we drew from the prior, logQ is just the prior density
        double logQOld = calculateNodeLogPrior(sOld, expHidden, piVals, shapes, hasFakeParent);
        double logQNew = calculateNodeLogPrior(sNew, expHidden, piVals, shapes, hasFakeParent);

        return logQOld - logQNew;
    }

    /**
     * Joint prior of the spikes on a single node, as computed by BranchSpikePrior, so that the
     * Hastings ratio cancels the prior ratio.
     */
    private double calculateNodeLogPrior(double[] s, double[] expHidden, double[] piVals, double[] shapes, boolean hasFakeParent) {
        double[] logP0 = new double[nTypes];
        double[] logP1 = new double[nTypes];
        double[] logProbs = new double[2];
        for (int i = 0; i < nTypes; i++) {
            BranchSpikePrior.branchSpikeLogProbs(s[i], expHidden[i], shapes[i], logProbs);
            logP0[i] = logProbs[0];
            logP1[i] = logProbs[1];
        }
        return BranchSpikePrior.nodeLogPrior(logP0, logP1, piVals, 0, hasFakeParent);
    }

    @Override
    public List<StateNode> listStateNodes() {
        final List<StateNode> list = new ArrayList<>();
        list.add(spikesInput.get());
        return list;
    }
}