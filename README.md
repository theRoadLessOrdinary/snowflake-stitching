# Snowflake Stitching

**Made for [Ink/Stitch](https://inkstitch.org) machine embroidery.**

An Inkscape extension for embroidery paths. It turns a branching drawing (a snowflake, a fern, a tree of lines that cross and touch each other) into one continuous path that covers every line, so it stitches out in one run with no jumps or trims. Where the path has to go back over a line to reach the next branch, it doubles back over the least total length possible.

![Snowflake Stitching demo](docs/demo.gif)

Menu: **Extensions > Map's Edge Tools > Embroidery > Stitch Paths > Snowflake Stitching** (extension ID `maps_edge.snowflake_stitching`). It is also a button on the [Map's Edge Tool Panel](https://github.com/theRoadLessOrdinary/maps-edge-panel).

## Using it

1. Select the branching path. It can be one path with many subpaths, several paths, or a group of paths. You can select several groups at once.
2. Run **Snowflake Stitching**.
3. Set **Join gap (mm)** if you need to, then click **Apply**.

Each selected group is routed on its own, and so is each set of selected paths that sit side by side in the same group or layer. Lines in one of those never join lines in another.

- **Paths:** the result replaces the first of them and keeps its id and style. The others are removed.
- **A group:** one new path takes the group's place. It keeps the group's id, label, transform and spot in the layer, and the style and Ink/Stitch settings of the first path inside the group.

A selected layer is left as it is. Undo puts everything back.

## What counts as connected

All the lines of one group (or one set of side-by-side paths) are treated as one drawing.

- Lines are split where they cross each other. The crossing becomes a junction the route can turn at.
- Where the end of one line touches the middle of another, that point becomes a junction too.
- Ends and crossings closer together than the join gap (0.1 mm by default) count as the same point.
- A line drawn twice in the same place counts once.

Straight lines and curves both work.

## How the route is chosen

This is the "route inspection" problem (also called the Chinese postman problem), with the start and end left free.

- Every junction where an odd number of lines meet forces the route either to start or end there, or to go back over some line next to it. The extension pairs those junctions up so that the total length gone over twice is as small as possible. The two junctions left unpaired become the start and the end.
- The start is the end nearest the first node of the original path.
- At each junction the route takes the straightest way on that still lets it cover everything.

The pairing uses NetworkX when it is installed in Inkscape's Python, which gives the exact minimum. Without it, the extension uses a simpler pairing that is usually, but not always, as short.

## Pieces that do not touch

If the lines of one group (or one set of paths) fall into separate pieces that do not touch, each piece becomes its own subpath of that one result, so Ink/Stitch jumps between them. A message says how many pieces there are. A larger join gap may connect them.

## Limits

- Lines that overlap along part of their length, without being the same line, are not merged.
- A path with a path effect has to be converted with **Path > Object to Path** first.

## Requirements

- Inkscape 1.x (developed and used on Inkscape 1.4.4, Flatpak, on Linux; other platforms have not been tried)
- Optional: NetworkX in Inkscape's Python, for the exact shortest route

## Install

Copy the files in this repository into a folder of their own inside Inkscape's user extensions directory, then restart Inkscape. To find that directory, open **Edit > Preferences > System** and look at **User extensions**. Typical locations:

| Install type | User extensions folder |
|---|---|
| Linux (native) | `~/.config/inkscape/extensions/` |
| Linux (Flatpak) | `~/.var/app/org.inkscape.Inkscape/config/inkscape/extensions/` |
| macOS | `~/Library/Application Support/org.inkscape.Inkscape/config/inkscape/extensions/` |
| Windows | `%APPDATA%\inkscape\extensions\` |

For example, on native Linux:

```bash
git clone https://github.com/theRoadLessOrdinary/snowflake-stitching.git \
    ~/.config/inkscape/extensions/snowflake-stitching
```

To uninstall, delete the folder and restart Inkscape.
