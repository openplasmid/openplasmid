# Following a label from Assembly to a saved sequence

## Reading the construct

The Assembly inspector and the **Annotations** tab in **Save construct** list the features inherited by the selected outcome. Each row gives the label, feature type, product location, and the part that supplied it. Rows are sorted by the lowest occupied product coordinate. Within a row, joined intervals retain their biological traversal order. The map can abbreviate or omit callouts when space is tight. The list includes every inherited feature.

| Case | How to read the result |
| --- | --- |
| Coordinates and strand | Positions start at 1 and include both ends. `complement(15..19)` places a feature on the reverse strand. Unknown or unstranded annotations retain their recorded strand state. |
| Crossing the origin | `join(22..24, 1..2)` describes one continuous five-base feature on a 24-base circle. Moving the coordinate origin does not truncate that feature. |
| Repeated parts | Each occurrence has its own feature identity, source part, and product coordinates. Two copies may legitimately share a display label. The report flags a `locus_tag` shared across parts for review, since the same tag in an INSDC entry should refer to the same gene. |
| Clipped annotation | A partial feature retains its label. A clipped coding sequence drops the original active translation. Coding-end, phase, and exception evidence are updated where the mapping supports them. |
| Omitted annotation | The report identifies the source part and source location. An uncertain, remote, or unrecorded location can prevent exact placement. A source feature can also lie entirely outside the retained strand. |
| Junction | A junction is a boundary between neighboring bases. At the origin of a circular product, those neighbors are the last base and base 1. |

Feature types, qualifiers, and source identities supply different information. A display label can come from an explicit label, a gene name, a product name, or another naming qualifier. OpenPlasmid preserves repeated qualifier values when choosing a name to display. The location conventions follow the [INSDC feature table definition](https://www.insdc.org/submitting-standards/feature-table/).

## Opening and saving from Gel

Right-click a sample band or its entry in the lane list. Choose **Open as new sequence** to inspect an independent draft in the Sequence workspace. **Save sequence with labels…** opens the draft and prompts for its project name. Overlapping bands offer each recorded contributor as a separate choice. An untreated or uncut sample opens its source sequence. A ladder band provides a size reference and has no sequence to save.

The new project record carries the selected record's annotations, strand assignments, and known duplex geometry. Its metadata identifies the source revision and, for a recorded product, the operation and output key.

## Saving a selection

Select bases in the Sequence workspace, then click **Save selection…** beside the selected coordinates. You can also right-click a feature label in the overview above the tracks and choose **Save selection as new sequence…**. Right-clicking a joined feature selects its exact parts together. If some parts have uncertain or remote coordinates, the menu applies to the clicked local part. Right-clicking an enzyme label selects the recognition sequence.

The same save action is available in the File menu and in the Sequence and Map context menus. Select All copies the complete record with its topology and feature qualifiers. A range creates a linear sequence in stored reference orientation. A multipart selection concatenates only the selected intervals. Source coordinates are recorded in the new project's sequence metadata.

Features within the selected region move to the corresponding coordinates. Intersecting features retain their labels and are marked partial when clipped. A feature whose placement is ambiguous can remain in the feature list with its source location in a note. Saving in the OpenPlasmid project preserves these annotations. FASTA exports carry sequence and header text only.
