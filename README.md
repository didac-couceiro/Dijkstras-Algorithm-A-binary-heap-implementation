# Dijkstra's algorithm implementation in C
This repository contains a C implementation of Dijkstra's algorithm, used for finding the shortest path between two nodes in a graph. The algorithm is implemented using a binary heap priority queue.

## Usage
To run the program, compile the source code and execute the generated binary file. A makefile is provided for convenience. The command make will compile the program, and make clean will remove the compiled files. The executable does not need any extra arguments.

The program uses a predefined graph, represented as an adjacency list. The nodes and edges of the graph are hard-coded in the main() function. To modify the graph, edit the contents of this function.

## Implementation details
The program defines four structures:

* <strong>aresta</strong>: represents an edge between two nodes, containing the adjacent node's number and the weight of the edge.
* <strong>node</strong>: represents a node in the graph, containing an array of aresta structures representing its adjacent edges.
* <strong>node_routing_status</strong>: represents the routing status of a node during the execution of Dijkstra's algorithm. Contains the minimum cost of the path found so far to this node and the parent node on this path.
* <strong>Cua_Prio_BH</strong>: represents a binary heap priority queue, used to store the nodes during the execution of Dijkstra's algorithm.
The main function first initializes the graph and the node_routing_status array. It then runs Dijkstra's algorithm with the starting node as node 0. The algorithm modifies the node_routing_status array to store the shortest path to each node from the starting node.

The binary heap priority queue is implemented using an array and the Cua_Prio_BH structure. The functions *CPBH_encua*, *CPBH_desencua*, *CPBH_reencua*, *CPBH_pare*, *CPBH_left_son*, *CPBH_right_son*, *CPBH_LookUp*, *CPBH_heapify_up*, and *CPBH_heapify_down* are used to manipulate the queue.
