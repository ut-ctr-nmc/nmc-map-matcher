"""
osm_overpass.py: Code for using Overpass to read OpenStreetMap data
@author: Kenneth Perrine
@contact: kperrine@utexas.edu
@organization: Network Modeling Center, Center for Transportation Research,
    Cockrell School of Engineering, The University of Texas at Austin
@version: 2.0

@copyright: (C) 2026, The University of Texas at Austin
@license: GPL v3

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
"""

import requests
from nmc_mm_lib import graph
from typing import Any, Hashable, NamedTuple, Sequence
import json
import logging
import time


class OSMReader:
    """
    OSMReader is a class that handles reading OSM data from the Overpass API
    and converting it into a graph.Map object.
    """

    class OverpassBounds(NamedTuple):
        """
        Definition for Overpass bounding box to limit queries
        """

        minLat: float
        maxLat: float
        minLon: float
        maxLon: float
        stepsNS: int = 1
        stepsEW: int = 1
        overlap: float = 0.05

    class Node(NamedTuple):
        """
        Internal record-keeping for OSMReader
        """

        id: Hashable
        lat: float
        lon: float
        signal: bool
        junction: bool

    class Way(NamedTuple):
        """
        Internal record-keeping for OSMReader
        """

        id: Hashable
        type: str
        name: str
        oneWay: bool
        motorway: bool
        tags: tuple[tuple[str, Hashable], ...]
        nodes: tuple["OSMReader.Node", ...]

    # Determine roadway types we're interested in. This is the body of the query: it
    # must leave the ways it selects in the default set for getChunk() to recurse
    # down to their nodes.
    #
    # The bus route relations are gathered into a named set outside of the union, so
    # that they only serve as a filter for service roads. (Inside the union, the
    # relations themselves landed in the result, and the recursion that follows then
    # pulled in every member way of every bus route crossing the bounding box,
    # regardless of roadway type and location: intercity routes brought in highways
    # far outside of the box.)
    HIGHWAY_CLAUSE: str = """
// Bus route relations, used only to filter service roads below:
relation["type"="route"]["route"="bus"] -> .busRoutes;
(
  // 1. Get all standard main highway types (excluding service), plus roads under
  // construction (highway=construction, with the eventual type in the "construction"
  // tag), which traffic may still use during construction, e.g. rebuilt frontage roads
  way["highway"~"^(motorway|trunk|primary|secondary|tertiary|motorway_link|trunk_link|primary_link|secondary_link|unclassified|residential|living_street|construction)$"];

  // 2. Isolate service roads that are part of active bus route relations
  way["highway"="service"](r.busRoutes);

  // 3. Isolate service roads explicitly tagged for bus access
  way["highway"="service"]["bus"~"^(yes|designated)$"];
  way["highway"="service"]["psv"="yes"];
);
    """
    TIMEOUT: int = 25
    RETRIES: int = 5  # Attempts per chunk when the Overpass server is busy
    RETRY_WAIT_SEC: int = 30  # Wait before a retry; multiplied by the attempt number
    CACHE_VERSION: int = 2  # 2: bus route query fix; list of bounding boxes
    nodeCache: dict[Hashable, Node]
    # Ways are keyed by their OSM ID rather than collected into a set. A set of
    # Way records iterates in an order that depends on the per-process hash of
    # the strings inside them, which made the order links were added to the map
    # differ on every run; see doc/performance.md.
    wayLkp: dict[Hashable, Way]
    wayNodeLkp: dict[Hashable, set[Hashable]]  # Node ID -> IDs of ways using it

    def __init__(
        self,
        endpoint: str,
        bounds: "OverpassBounds | Sequence[OverpassBounds]",
        cacheFilename: str | None = None,
    ) -> None:
        """
        @param bounds: One bounding box, or several that together cover the area of
            interest; they may overlap, as ways and nodes are only stored once
        @param cacheFilename: If given, geoRead() reads previously fetched OSM data from
            this JSON file rather than querying Overpass, and writes the file after a query
        """
        self.endpoint = endpoint
        self.boundsList: tuple[OSMReader.OverpassBounds, ...] = (
            (bounds,) if isinstance(bounds, OSMReader.OverpassBounds) else tuple(bounds)
        )
        if not self.boundsList:
            raise ValueError("At least one bounding box is needed")
        self.cacheFilename = cacheFilename

    def geoRead(self) -> None:
        """
        Queries Overpass API for OSM data within the specified bounding box, or reads it
        from the cache file if one was given and it matches the requested query
        """
        self.nodeCache = {}
        self.wayLkp = {}
        self.wayNodeLkp = {}

        if self.cacheFilename and self.cacheRead():
            return

        for boundsIdx, bounds in enumerate(self.boundsList):
            logging.info(
                f"Fetching {bounds.stepsEW}x{bounds.stepsNS} OSM data for bounding box "
                f"{boundsIdx + 1} of {len(self.boundsList)}"
            )
            blockWidth = (bounds.maxLon - bounds.minLon) / bounds.stepsEW
            blockHeight = (bounds.maxLat - bounds.minLat) / bounds.stepsNS
            for vStep in range(bounds.stepsNS):
                for hStep in range(bounds.stepsEW):
                    lowCoords = (
                        bounds.minLat + blockHeight * vStep - blockHeight * bounds.overlap,
                        bounds.minLon + blockWidth * hStep - blockWidth * bounds.overlap,
                    )
                    highCoords = (
                        bounds.minLat
                        + blockHeight * (vStep + 1)
                        + blockHeight * bounds.overlap,
                        bounds.minLon
                        + blockWidth * (hStep + 1)
                        + blockWidth * bounds.overlap,
                    )
                    self.getChunk(lowCoords, highCoords)

        if self.cacheFilename:
            self.cacheWrite()

    def addWay(self, way: Way) -> None:
        """
        Internal function that records a way and the nodes it runs through. Ways
        are keyed by ID, so a way that arrives twice (which happens when
        bounding-box chunks overlap) is stored once regardless of arrival order.

        @param way: The way to record
        """
        if way.id in self.wayLkp:
            return
        self.wayLkp[way.id] = way
        for node in way.nodes:
            self.wayNodeLkp[node.id] |= {way.id}

    def sortedNodes(self) -> list[Node]:
        """
        Internal function that returns the fetched nodes in a stable order. The
        order nodes arrive in from Overpass is not guaranteed, so ordering by ID
        is what makes repeated fetches of the same area agree.

        @return: The nodes, ordered by node ID
        """
        return sorted(self.nodeCache.values(), key=lambda node: node.id)  # type: ignore[arg-type,return-value]

    def sortedWays(self) -> list[Way]:
        """
        Internal function that returns the fetched ways in a stable order, for
        the same reason as sortedNodes(). This governs the order links are added
        to a graph.Map, which decides ties among equally-close candidate links
        during map matching, so it must not vary from run to run.

        @return: The ways, ordered by way ID
        """
        return sorted(self.wayLkp.values(), key=lambda way: way.id)  # type: ignore[arg-type,return-value]

    def cacheSignature(self) -> dict[str, Any]:
        """
        Internal function that describes the query that a cache file was built from, so that
        a stale cache is detected rather than silently used
        """
        return {
            "version": self.CACHE_VERSION,
            "endpoint": self.endpoint,
            "bounds": [dict(bounds._asdict()) for bounds in self.boundsList],
            "highwayClause": self.HIGHWAY_CLAUSE,
        }

    def cacheRead(self) -> bool:
        """
        Internal function that attempts to populate nodes and ways from the cache file,
        returning True if that succeeded

        @return True if the cache was usable; False if Overpass needs to be queried
        """
        assert self.cacheFilename
        try:
            with open(self.cacheFilename, mode="rt") as cacheFile:
                cache = json.load(cacheFile)
        except FileNotFoundError:
            logging.info(f"No OSM cache at {self.cacheFilename}; querying Overpass API")
            return False
        except (OSError, json.JSONDecodeError) as exc:
            logging.warning(f"Cannot read OSM cache {self.cacheFilename}: {exc}")
            return False

        if cache.get("signature") != self.cacheSignature():
            logging.info(
                f"OSM cache {self.cacheFilename} was built from a different query; querying Overpass API"
            )
            return False

        logging.info(f"Reading OSM data from cache {self.cacheFilename}")
        try:
            for nodeRec in cache["nodes"]:
                node = OSMReader.Node(**nodeRec)
                self.nodeCache[node.id] = node
                self.wayNodeLkp[node.id] = set()
            for wayRec in cache["ways"]:
                nodes = tuple(self.nodeCache[nodeID] for nodeID in wayRec["nodes"])
                self.addWay(
                    OSMReader.Way(
                        id=wayRec["id"],
                        type=wayRec["type"],
                        name=wayRec["name"],
                        oneWay=wayRec["oneWay"],
                        motorway=wayRec["motorway"],
                        tags=tuple(sorted((k, v) for k, v in wayRec["tags"])),
                        nodes=nodes,
                    )
                )
        except (KeyError, TypeError, ValueError) as exc:
            logging.warning(
                f"OSM cache {self.cacheFilename} is malformed ({exc}); querying Overpass API"
            )
            self.nodeCache = {}
            self.wayLkp = {}
            self.wayNodeLkp = {}
            return False

        logging.info(
            f"Cached nodes: {len(self.nodeCache)}; Cached ways: {len(self.wayLkp)}."
        )
        return True

    def cacheWrite(self) -> None:
        """
        Internal function that stores the fetched nodes and ways to the cache
        file. Nodes and ways are written in ID order so that the same query
        produces the same file byte for byte, which makes the file diffable and
        keeps a cached run identical to the fetch it came from.
        """
        assert self.cacheFilename
        cache = {
            "signature": self.cacheSignature(),
            "nodes": [dict(node._asdict()) for node in self.sortedNodes()],
            "ways": [
                {
                    "id": way.id,
                    "type": way.type,
                    "name": way.name,
                    "oneWay": way.oneWay,
                    "motorway": way.motorway,
                    "tags": [[k, v] for k, v in way.tags],
                    "nodes": [node.id for node in way.nodes],
                }
                for way in self.sortedWays()
            ],
        }
        logging.info(f"Writing OSM cache to {self.cacheFilename}")
        try:
            with open(self.cacheFilename, mode="wt") as cacheFile:
                json.dump(cache, cacheFile)
        except OSError as exc:
            logging.warning(f"Cannot write OSM cache {self.cacheFilename}: {exc}")

    # Link IDs pack the way ID, the segment's position along the way, and the direction
    # of travel into one integer (see packLinkID()). Segment numbers take up these bits:
    LINK_SEG_BITS: int = 19

    @staticmethod
    def packLinkID(wayID: int, segment: int, reverse: bool) -> int:
        """
        Forms the ID of a link: the OSM way ID times 2^20, plus the segment number (0 for
        the first stretch of the way between junctions) times 2, plus 1 for the direction
        against the way's node order. This is unique for every link and fits in a signed
        64-bit integer (PostgreSQL bigint) for way IDs below 2^43.

        Text IDs formed from the way ID and end nodes were not unique: a two-way loop that
        meets other roads at only two nodes has two stretches between the same nodes.

        @param wayID: The OSM way ID
        @param segment: The 0-based number of the stretch along the way
        @param reverse: True for travel against the way's node order
        @return: The link ID
        """
        if not 0 <= segment < 1 << OSMReader.LINK_SEG_BITS:
            raise ValueError(f"Way {wayID} has too many segments ({segment + 1})")
        if not 0 <= wayID < 1 << (63 - OSMReader.LINK_SEG_BITS - 1):
            raise ValueError(f"Way ID {wayID} is out of range for a link ID")
        return (wayID << (OSMReader.LINK_SEG_BITS + 1)) | (segment << 1) | int(reverse)

    @staticmethod
    def unpackLinkID(linkID: int) -> tuple[int, int, bool]:
        """
        Reverses packLinkID().

        @return: (way ID, segment number, reverse)
        """
        return (
            linkID >> (OSMReader.LINK_SEG_BITS + 1),
            (linkID >> 1) & ((1 << OSMReader.LINK_SEG_BITS) - 1),
            bool(linkID & 1),
        )

    def addToMap(self, map: graph.Map) -> None:
        """
        Utility for loading the OSM Nodes and Ways to a None/Link representation in given graph.Map

        Links are identified by packLinkID(). Each link's metadata also has a "label" that
        is readable: "{way ID}:{segment}{f|r}:{start node ID}->{end node ID}", with "f" for the
        direction of the way's node order and "r" against it (a closed loop way that only
        meets other roads where it starts has the same end nodes in both directions).
        """
        logging.info("Loading into map")
        addedNodes: set[OSMReader.Node] = set()

        # Traverse through nodes in each Way, breaking apart sections between
        # nodes into links:
        linkCount = 0
        reversedLinkCount = 0
        # Ways are walked in ID order. The order links land in the map decides
        # their treeIndex, which breaks ties among equally-close candidates in
        # Map.findPointsOnLinks(), so an unstable order here would change which
        # path wins from one run to the next:
        for way in (w for w in self.sortedWays() if len(w.nodes) > 1):
            startIdx = 0
            segment = 0
            for index, node in enumerate(way.nodes):
                endFlag = False
                if index == len(way.nodes) - 1 or len(self.wayNodeLkp[node.id]) > 1:
                    endFlag = True
                if index == 0 or endFlag:
                    if node not in addedNodes:
                        map.addNode(
                            nodeID=node.id,
                            lonHoriz=node.lon,
                            latVert=node.lat,
                            metadata={
                                k: v
                                for k, v in zip(node._fields, node)
                                if k not in {"id", "lat", "lon"}
                            },
                        )
                        addedNodes |= {node}
                    if endFlag and index > startIdx:
                        controlPoints = [
                            (n.lon, n.lat) for n in way.nodes[startIdx : index + 1]
                        ]
                        metadata = {
                            k: dict(v) if k == "tags" and isinstance(v, tuple) else v # type: ignore
                            for k, v in zip(way._fields, way)
                            if k not in {"id", "nodes"}
                        }
                        startNodeID = way.nodes[startIdx].id
                        map.addLink(
                            linkID=self.packLinkID(int(way.id), segment, False),  # type: ignore[arg-type]
                            origNodeID=startNodeID,
                            destNodeID=node.id,
                            controlPoints=controlPoints,
                            metadata=metadata
                            | {"label": f"{way.id}:{segment}f:{startNodeID}->{node.id}"},
                        )
                        linkCount += 1
                        if not way.oneWay:
                            # We need our map to be unidirectional, so create reverse link:
                            map.addLink(
                                linkID=self.packLinkID(int(way.id), segment, True),  # type: ignore[arg-type]
                                origNodeID=node.id,
                                destNodeID=startNodeID,
                                controlPoints=reversed(controlPoints),
                                metadata=metadata
                                | {"label": f"{way.id}:{segment}r:{node.id}->{startNodeID}"},
                            )
                            reversedLinkCount += 1
                        startIdx = index
                        segment += 1
        logging.info(
            f"Number of nodes: {len(addedNodes)}; Number of links: {linkCount}; Reversed: {reversedLinkCount}"
        )

    def getChunk(self, lowCoords, highCoords):
        """
        Internal function to make a single Overpass API query for the specified bounding box
        """
        queryStr = f"[out:json][timeout:{self.TIMEOUT}][bbox:{lowCoords[0]},{lowCoords[1]},{highCoords[0]},{highCoords[1]}];{self.HIGHWAY_CLAUSE}(._;>;);out meta;"
        logging.info(
            f"Fetching from Overpass API ({lowCoords[0]:.3f}, {lowCoords[1]:.3f})-({highCoords[0]:.3f}, {highCoords[1]:.3f})"
        )
        logging.debug(f"Query: {queryStr}")
        headers = {
            "Accept": "application/json",
            "Content-Type": "text/plain",
            "User-Agent": "NMCMapMatcher/2.0",
        }
        # The public Overpass servers turn away requests when busy (429, 502, 503, 504);
        # with many chunks to fetch, retry those after a growing wait:
        for attempt in range(1, self.RETRIES + 1):
            response = requests.post(
                self.endpoint,
                data={"data": queryStr},
                headers=headers,
                timeout=self.TIMEOUT + 60,
            )
            if response.status_code not in (429, 502, 503, 504) or attempt == self.RETRIES:
                break
            waitSec = self.RETRY_WAIT_SEC * attempt
            logging.warning(
                f"Overpass API returned {response.status_code}; retrying in {waitSec} s "
                f"(attempt {attempt} of {self.RETRIES})"
            )
            time.sleep(waitSec)
        response.raise_for_status()
        result = response.json()
        # A query that runs out of time or memory on the server still comes back as
        # HTTP 200, with a "remark" and partial or no data, which must not pass quietly:
        if "runtime error" in result.get("remark", ""):
            raise RuntimeError(f"Overpass API query failed: {result['remark']}")
        # How current the server's copy of OpenStreetMap is:
        logging.info(
            f"OSM data as of {result.get('osm3s', {}).get('timestamp_osm_base', 'unknown')}"
        )

        # Pass #1: Nodes:
        nodeCount = 0
        for element in result["elements"]:
            if (
                "type" in element
                and element["type"] == "node"
                and element["id"] not in self.nodeCache
            ):
                sigFlag = False
                junctFlag = False
                if "tags" in element and "highway" in element["tags"]:
                    sigFlag = element["tags"]["highway"] == "traffic_signals"
                    junctFlag = element["tags"]["highway"] == "motorway_junction"
                self.nodeCache[element["id"]] = OSMReader.Node(
                    id=element["id"],
                    lat=element["lat"],
                    lon=element["lon"],
                    signal=sigFlag,
                    junction=junctFlag,
                )
                self.wayNodeLkp[element["id"]] = set()
                nodeCount += 1

        # Pass #2: Ways:
        wayCount = 0
        for element in result["elements"]:
            if "type" in element and element["type"] == "way":
                if "tags" in element and "highway" in element["tags"]:
                    ourName = (
                        element["tags"]["name"].strip()
                        if "name" in element["tags"]
                        else "none"
                    )
                    motorway = element["tags"]["highway"] == "motorway"
                    oneWay = False
                    if "oneway" in element["tags"]:
                        if (
                            element["tags"]["oneway"] == "yes"
                            or element["tags"]["oneway"] == "1"
                        ):
                            # Make sure we aren't fighting with a bus exception:
                            if (
                                "oneway:bus" not in element["tags"]
                                or element["tags"]["oneway:bus"] != "no"
                            ):
                                oneWay = True
                        elif element["tags"]["oneway"] == "-1":
                            # Reverse one-way: why does it exist?
                            element["nodes"] = list(reversed(element["nodes"]))
                            oneWay = True
                    nodes = tuple(self.nodeCache[nodeID] for nodeID in element["nodes"])
                    self.addWay(
                        OSMReader.Way(
                            id=element["id"],
                            type=element["tags"]["highway"],
                            name=ourName,
                            oneWay=oneWay,
                            motorway=motorway,
                            # Tags are sorted so that a way is described the same
                            # way regardless of the order Overpass listed its tags:
                            tags=tuple(
                                sorted(
                                    (k, v)
                                    for k, v in element["tags"].items()
                                    if k != "name"
                                )
                            ),
                            nodes=nodes,
                        )
                    )
                    wayCount += 1
        logging.info(f"New nodes: {nodeCount}; New ways: {wayCount}.")
        return nodeCount
