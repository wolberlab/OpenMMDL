**OpenMMDL Analysis GUI**
=========================

The **OpenMMDL Analysis GUI** is a browser interface for **OpenMMDL Analysis**. It covers both
sides of the analysis:

* **Run a new analysis**: pick the topology, trajectory and ligand, set the options and start
  ``openmmdl analysis`` with a live log.
* **Open analysis results**: explore the folder of a finished analysis (one started from the GUI
  or from the command line) interactively.

Start it with:

.. code-block:: text

    openmmdl analysis-gui

The GUI runs on your own computer (``http://127.0.0.1:5050``) and opens in your browser. Nothing
is uploaded: files are read where they are, so large trajectories are no problem.

.. code-block:: text

    openmmdl analysis-gui path/to/results   # open a results folder right away
    openmmdl analysis-gui --port 5051        # another port
    openmmdl analysis-gui --no-browser       # do not open a browser tab

Run a new analysis
------------------

The form asks only for what every analysis needs: topology, trajectory, ligand SDF, ligand residue
name and the output folder. All other options of ``openmmdl analysis`` are under *Advanced
options* (their defaults are those of the command line; hover the ⓘ next to a field for its help
text). The command that will run can be shown and copied next to the form.

* **Drag and drop**: drop the topology, trajectory and SDF onto the drop area (or onto a single
  field); they go to the right fields by file extension. Dropped files are copied into
  ``<output folder>/inputs`` (a folder under ``~/openmmdl_analysis`` is chosen when no output folder
  is set yet). *Browse* picks files where they are, without copying.
* **Simulation folder**: *Use a simulation folder…* fills in the topology, trajectory and ligand SDF
  from the ``Final_Output`` (or ``MD_Postprocessing``) folder of ``openmmdl simulation``.
* **Ligand**: when a PDB topology is selected, its residues are inspected and the ligand residue
  name is suggested.
* *Work on a copy of the topology* (under *Advanced options*) is on by default, because the
  analysis rewrites its topology file in place.
* On Windows, keep the output folder path short (or enable long paths): the analysis writes files
  up to about 150 characters deep inside it, and Windows limits paths to 260 characters.

While the analysis runs, the GUI shows the overall progress with an estimate of the time left, what
is running right now (for example frames done and time per frame), and every step of the run with
the time it took: the steps follow the chosen options, and each binding-mode pass (by residue, by
ligand atom) lists its own steps. The full log is shown next to it; Python warnings of the
libraries are hidden unless *Show Python warnings* is ticked. A run can be cancelled. When it
finishes, *Open results* opens the explorer.

Explore results
---------------

Open a results folder with *Open results*. The bar on top switches between the two partner groupings
written by the analysis (*Residue*: ``BindingModes_residue``; *Ligand atom*:
``BindingModes_ligand``) and between three layouts:

* **Docked 3D**: the analysis tabs with the 3D view docked on the right (the divider can be dragged).
* **Full width**: each tab uses the full width; the 3D view is its own tab and appears next to the
  2D view in *Binding modes*.
* **Report**: all sections on one page, for reading or printing.

Below it, two filters apply to every statistic:

* **Frames**: drag over the ligand RMSD to choose the frames that interaction shares, binding modes,
  the Markov chain, lifetimes, the similarity map and the whole-run pharmacophore are computed from;
  double-click for all frames. *Zoom charts to frames* shows only the chosen frames on the x axis of
  the time charts. Use the range, for example, to leave out a stretch you judge to be
  relaxation, or to compare the first and second half of a run. A change in the ligand RMSD can
  also be a real change of binding mode, so check the binding-mode strip before leaving frames out.
  Frames outside the range are greyed out on every barcode and strip.
* **Occupancy ≥**: hides interactions present in fewer frames of the range from the interaction
  views and the similarity map.

Tabs:

* **Overview**: key numbers, the most frequent interactions, the settings of the run and warnings
  from ``openmmdl.log``. *Methods text* writes a methods paragraph for the shown results: package
  versions, the frames used, the PLIP criteria and the binding-mode threshold. *Provenance JSON*
  saves the same as data.
* **Interactions**: five views of the interactions, filtered by type, search and the threshold:

  * *Timeline*: the barcode of every interaction over the frames. Click an interaction to show it
    in 3D, or click a barcode to jump to that frame.
  * *Per residue*: the share of frames each residue holds each interaction type, stacked by type
    (above 1.0 when a residue makes several interactions of a type). Click a bar to show it in 3D.
  * *Per frame*: the number of interactions in every frame, with the mean over the range, and a
    residue × frame strip that is darker where a residue makes more contacts.
  * *Superfeatures*: as in a dynophore, each ligand feature (an interaction type on the same ligand
    atoms) against its protein partners; every cell is the share of frames that pair interacts, and
    the first column how often the feature interacts with any partner.
  * *Lifetimes*: how long an interaction lasts once formed. Every uninterrupted stretch of frames
    is one event; Kaplan–Meier survival curves count stretches still formed at the end of the range
    as censored. The table gives the events, the mean lifetime (area under the curve) and the
    longest stretch, in trajectory frames.
  * *Distances*: the distance between the ligand and protein side of each interaction in every
    frame, present or not, against the cutoff PLIP detects it by (hydrophobic contacts between the
    closest carbons, H-bonds between donor and acceptor, salt bridges and π interactions between
    the group centres). Interactions that are nearly formed show up here. It shows the selected
    interactions, else the six most frequent; water bridges and metal complexes have no single
    distance.

  With more frames than the barcode has pixels, each column shows the share of its frames with the
  interaction as bar height.
* **Binding modes**: the binding modes are recomputed live from ``df_all.csv``; the threshold
  slider has the same meaning as ``openmmdl analysis -b``. For the selected mode:

  * the ligand in 2D, either as a depiction with coloured halos on the interacting atoms or as the
    ProLIF ligand network;
  * chips to switch single interactions, or all interactions of one type, on and off. Clicking an
    atom in the depiction, or a residue or edge in the network, does the same. The 2D views and
    the 3D view always show the same interactions;
  * the representative frame (the frame whose contacts are closest to the mode average) and where
    the mode occurs along the trajectory.

  *Compare binding modes* puts two modes side by side: their share of frames, representative
  frames, mean ligand RMSD (from *RMSD over time*, over each mode's frames) and number of
  interactions; the ligand RMSD between their representative poses, once fitted on the protein
  backbone (how far the pose moves in the pocket) and once with the ligands fitted onto each other
  (how different their shapes are); and which interactions and residues they share or have alone.
  The 3D view overlays the two modes at the same time.

* **Markov chain**: the transitions between binding modes as an interactive graph, recomputed with
  the rules of the analysis (minimal transition share as ``-m``, node colours by the third of the
  trajectory a mode mostly occurs in). Hover a node or edge for numbers, click a node to select
  the mode, drag nodes, scroll to zoom and drag the background to pan. The strip below shows the
  binding mode of every frame. An orange outline marks the mode of the frame shown in 3D; while the
  trajectory plays it moves through the chain and the transition taken lights up. *Dwell times*
  shows how long the ligand stays in each of the 10 most frequent modes once it enters
  (Kaplan–Meier, censored at the end of the range), which needs no Markov assumption. Each mode is
  shown as the ligand with its interactions highlighted; the arrow next to a mode lists its
  interactions, with a link to the *Binding modes* tab.
* **RMSD**: RMSD over time as an interactive chart, with the binding mode of every frame in a strip
  under it (the 10 most frequent modes in colour, the rest grey); hover the strip to see the mode as
  the ligand with its interactions highlighted. Click it for a card with the mode's interactions (what
  interacts with what) and a link to the *Binding modes* tab; the mode is selected in 3D too. Every series is fitted on the protein backbone of
  frame 0 and the ligand is not refitted, so the ligand RMSD measures how far the pose moves in the
  pocket; *Under 2 Å* gives how often it stays within 2 Å of the start. *Starting contacts kept* is
  the share of the first analysed frame's interactions present in each frame. Below is the
  interaction-fingerprint similarity between frames (Tanimoto of the frames' interaction sets, with
  the binding mode of every frame along the edges) next to the frame-to-frame RMSD figure if it was
  computed. Blocks on the diagonal of the similarity map are binding modes.
* **Dynamics**: computed from the trajectory the first time the tab opens (a few seconds for a
  hundred frames). *Frames* at the top chooses what the RMSF, the means and the distributions cover:
  the frame range, or one binding mode's frames (picked there, in the table below, or anywhere else
  in the GUI). *Ligand flexibility* colours every heavy atom of the ligand by its RMSF over those
  frames, from green (least mobile) to red, on the 2D depiction and, with *Colour the 3D ligand*, in 3D. *Fit on protein*
  fits every frame on the protein backbone, so it includes the whole ligand moving in the pocket;
  *Fit on ligand* fits the ligand onto its own mean structure and leaves only its internal
  flexibility. *Protein flexibility* is the Cα RMSF per residue, with the residues that interact with
  the ligand marked in green. *Ligand properties* shows, for every frame, the buried fraction (share
  of the ligand's own surface covered by the receptor), the solvent-accessible surface in the
  complex, the 3D polar surface area of the ligand alone (N, O and their hydrogens), the radius of
  gyration and the intramolecular H-bonds (donor–acceptor ≤ 3.0 Å, angle ≥ 150°, at least three
  bonds apart), each with its distribution over the chosen frames; a table gives their means for the
  frame range and for each of the 10 most frequent binding modes; the arrow next to a mode lists its
  interactions, with a link to the *Binding modes* tab. Surfaces are computed with MDTraj's
  Shrake–Rupley (probe 1.4 Å) without waters. *Torsions* numbers every rotatable bond of a
  small-molecule ligand on its depiction and shows each as a dial: the dihedral of every chosen
  frame around the circle, time running outwards, with where the angle mostly is and how often it
  jumps by more than 60° between consecutive frames. *Pocket exit* is the distance of the ligand
  centre from its position in the first analysed frame (fitted on the protein backbone), with the
  frames beyond an adjustable threshold flagged. *Measurements* follows the distances, angles and
  dihedrals of atoms picked with *Measure* in the 3D view. A new frame range only recomputes the
  RMSF.
* **Waters**: water bridges over time and, if ``-w`` was used, the stable water clusters, which can
  be shown in 3D. For every water bridge a pie chart shows which water molecules mediate it (as the
  ``Barcodes/Waterbridge_Piecharts`` figures; waters under 7% of the bridged frames are merged), and a
  strip below shows the bridging water of every frame, so exchanges are visible. Click a slice to
  show a frame with that water. Above them, *water sites* gives per bridge the number of waters,
  the exchanges (another water in the next analysed frame), and the mean and longest stay of one
  water: a long stay points to a structural water, many exchanges to a transient one.
* **Files**: every file of the folder; figures are shown as a gallery. *All figures (.zip)*,
  *Everything (.zip)* and *Folder (.zip)* download them as one archive.

Exporting
---------

Every figure of the GUI can be downloaded as it is shown, with the current threshold, selection
and zoom:

* **Markov chain** and **RMSD**: SVG or PNG (RMSD also as CSV).
* **Binding modes**: the 2D depiction as SVG or PNG, the ProLIF network as PNG, and all binding
  modes of the current threshold as CSV (frames, representative frame, interactions).
* **Interactions**: the barcode chart as PNG and the interactions with their frames as CSV.
* **3D view**: *PNG* saves the current view at twice the screen resolution; *PDB* saves the
  structure as loaded (protein, ligand and bridging waters) with the coordinates of the frame shown.
* **Dynamics**: the RMSF picture as SVG or PNG, and the atom RMSF, residue RMSF and ligand
  properties of every frame as CSV.
* **Pharmacophore**: *Download .pml* saves the shown features as a LigandScout pharmacophore.

In the Markov chain, *Structures* draws every binding mode as the ligand with that mode's
interactions highlighted (the same colours as in *Binding modes*); hovering a node shows a larger
version.

The 3D view plays the trajectory from ``Visualization/interacting_waters.dcd`` frame by frame
(*Space* plays and pauses, the arrow keys step, *Shift* + arrow and the *‹ mode* / *mode ›* buttons
jump to the previous or next change of binding mode) and draws the interactions of the current frame as
dashed lines. It can also show:

* **Pharmacophore**: LigandScout features (hydrophobic, H-bond acceptor and donor, aromatic,
  positive and negative ionizable) at the mean position of each interaction, as in the
  ``combopharm.pml`` written by ``-p``: of the *Whole run* (interactions above the threshold) or of
  a *Binding mode* (the selected one, else the one of the shown frame, averaged over its frames).
  Donors and acceptors are drawn as vectors, aromatic interactions as rings with their normal. The
  features follow the threshold and the interaction toggles, and hovering an interaction
  highlights its feature. The pharmacophore is computed from ``df_all.csv``, so ``-p`` is not
  needed.
* **Clouds**: the points of ``clouds.json`` for each interaction type, either as dots or as a
  smoothed surface enclosing where the interaction occurs in at least the chosen share of frames.
* the bridging waters.
* **Compare**: two binding modes at their representative frames at once. The view shows the first
  one with its interactions; the ligand and interacting residues of the second are overlaid in
  violet, fitted on the protein backbone of the shown frame, so it is visible whether the modes are
  the same pose with other contacts or different poses. The choice is shared with *Compare binding
  modes* in the *Binding modes* tab, which lists what differs.
* **Measure**: choose *Distance* (two atoms), *Angle* (three) or *Dihedral* (four) and click the
  atoms (a click on a stick takes its nearest atom). Each measurement is followed over the
  trajectory in *Dynamics › Measurements* and drawn in 3D; add as many as needed.

To play long trajectories smoothly, the 3D view fetches only the atoms it draws (backbones, the
ligand, cofactors, waters and the residues within 10 Å of the ligand), 16 frames at a time; the
other side chains keep the coordinates of the topology. *PDB* still saves every atom of the frame.

.. note::

    The binding modes in the GUI use every interaction above the threshold. The figures and the
    ``top_10_binding_modes.csv`` written by ``openmmdl analysis`` leave out one interaction column
    when grouping frames, so for some systems their mode numbering differs; the GUI then says so
    above the list of modes.

For developers
--------------

The page is written in TypeScript in ``frontend/analysis_gui`` and built into
``openmmdl/openmmdl_analysis_gui/static``. The built files are committed, so users do not need
Node.js. After changing the frontend:

.. code-block:: text

    cd frontend/analysis_gui
    npm ci
    npm run build       # bundles the page and copies vis-network next to it
    npm test            # binding-mode, Markov and pharmacophore tests
    npm run typecheck
