
Dijkstra-BinHeap: Dijkstra-BinHeap.o
	gcc -Wall -o Dijkstra-BinHeap Dijkstra-BinHeap.o -lm

Dijkstra-BinHeap.o:
	gcc -c Dijkstra-BinHeap.c

clean:
	rm *.o
	rm Dijkstra-BinHeap
	ls