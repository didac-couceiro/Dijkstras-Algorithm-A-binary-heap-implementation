//Dídac Couceiro Carreño - 1637620

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <limits.h>

#define MAXNum_levels 60
#define U_INFINITY 9999999
#define NNODES 21
#define MAXFLOAT 99999.

void ExitError(const char *lloc, const char *miss, int err) { fprintf (stderr, "\nERROR %s: %s.\nAbortem el procés ...\n\n", lloc, miss); exit(err); }

typedef struct{ 
    unsigned num_node_adjacent; 
    float temps; 
}aresta;

typedef struct{ 
    unsigned n_arestes; 
    aresta arestes[5]; 
}node;

typedef struct{ 
    float cost_g; 
    unsigned node_pare; 
}node_routing_status;

typedef struct{
    short nlevels; 
    unsigned long last_level_size; 
    unsigned *Cua_Prio_BH_level[MAXNum_levels]; //Cua_Prio_BH_level[nivell][index] hi guarem l'index que te cada node al vector
}Cua_Prio_BH;

typedef struct{
    int level;
    unsigned long index;
}CPBH_Element;

int Dijkstra(unsigned, node *, node_routing_status *, unsigned);
CPBH_Element CPBH_pare(CPBH_Element, Cua_Prio_BH *);
CPBH_Element CPBH_left_son(CPBH_Element, Cua_Prio_BH *);
CPBH_Element CPBH_right_son(CPBH_Element, Cua_Prio_BH *);
int CPBH_EsBuit(Cua_Prio_BH *);
unsigned CPBH_desencua(Cua_Prio_BH *, node_routing_status *);
int CPBH_encua(unsigned, node_routing_status *, Cua_Prio_BH *);
void CPBH_reencua(unsigned, node_routing_status *, Cua_Prio_BH *);
CPBH_Element CPBH_LookUp(unsigned, Cua_Prio_BH *);
void CPBH_heapify_up(CPBH_Element, Cua_Prio_BH *, node_routing_status *);
void CPBH_heapify_down(CPBH_Element, Cua_Prio_BH *, node_routing_status *);
void imprimirBH(Cua_Prio_BH,node_routing_status *nods);
int dos_elevat(int);
CPBH_Element fill_cost_minim(CPBH_Element, Cua_Prio_BH *,node_routing_status *);

int main() { register unsigned v;
/* Inicialitzacio */
    node_routing_status status_nodes[NNODES];
    node nodes[NNODES] = {
        {3, { {1, 0.528},   {2, 0.495},   {3, 0.471} }},                 // 0
        {2, { {0, 0.528},   {3, 0.508} }},                               // 1
        {4, { {0, 0.495},   {3, 3.437},   {5, 12.033},  {15, 34.852} }}, // 2
        {4, { {0, 0.471},   {1, 0.508},   {2, 3.437},   {4, 23.155} }},  // 3
        {4, { {3, 23.155},  {5, 6.891},   {6, 4.285},   {7, 0.520} }},   // 4
        {2, { {2, 12.033},  {4, 6.8910} }},                              // 5
        {3, { {4, 4.285},   {7, 0.630},   {8, 17.406} }},                // 6
        {2, { {4, 0.520},   {6, 0.630} }},                               // 7
        {5, { {6, 17.406},  {9, 6.657},   {10, 15.216}, {11, 10.625}, {12, 17.320} }}, // 8
        {2, { {8, 6.657},   {12, 16.450} }},                             // 9
        {2, { {8, 15.216},  {14, 12.373} }},                             // 10
        {2, { {8, 10.625},  {12, 3.618} }},                              // 11
        {3, { {8, 17.320},  {9, 16.450},  {11, 3.618} }},                // 12
        {2, { {14, 4.450},  {19, 6.450} }},                              // 13
        {4, { {10, 12.373}, {13, 4.450},  {15, 16.178}, {19, 5.203} }},  // 14
        {5, { {2, 34.852},  {14, 16.178}, {16, 4.818},  {18, 3.877},  {19, 19.131} }}, // 15
        {3, { {15, 4.818},  {17, 3.199},  {18, 2.976} }},                // 16
        {2, { {16, 3.199},  {18, 20.832} }},                             // 17
        {4, { {15, 3.877},  {16, 2.976},  {17, 20.832}, {20, 2.510} }},  // 18
        {4, { {13, 6.450},  {14, 5.203},  {15, 19.131}, {20, 13.313} }}, // 19
        {2, { {18, 2.510},  {19, 13.313} }} };                           // 20
    unsigned node_origen = 0;

    if(Dijkstra(node_origen, nodes, status_nodes, NNODES) == 66) ExitError("a Dijkstra", "no és possible allocatar memòria per la cua", 66);

/* Detecció dels nodes extremals: són els que no són pare de ningú */
    char EsPare[NNODES] = { 0U };
    for (v=1; v < NNODES; v++) {

        if(!(status_nodes[v].cost_g < MAXFLOAT)) ExitError("al graf", "hi ha nodes inaccessibles", 3);
        EsPare[status_nodes[v].node_pare] = 1;
    }

/* Per cada node extremal trobem el camí des-de l'origen */
    unsigned Cami[NNODES];
    for(v=1; v < NNODES; v++) {
        if(EsPare[v]) continue;
        register int l = 0;
        Cami[0] = v;
        do { l++; Cami[l] = status_nodes[Cami[l-1]].node_pare;} while (Cami[l]) ;
        fprintf(stdout, "[0]");
        for(l-- ; l >= 0; l--) fprintf(stdout, " -- %g --> [%d]", status_nodes[Cami[l]].cost_g, Cami[l]) ;
        fprintf(stdout, "\n");
    }
    return 0;
}


/* La fase d'inicialització de Dijkstra inclou establir
 *          nodstatus[u].cost_g := MAXFLOAT;     i     Node_es_a_S[v] = 0;
 * per a tot node v.
 *
 * Per altra banda quan un node entra a la cua (s'encua) ho fa amb nodstatus[v].cost_g < MAXFLOAT
 * i pot fer una de les dues accions següents:
 *     * Moure's dins de la cua (reencua) amb un valor nodstatus[v].cost_g < MAXFLOAT més baix del que tenia fins la iteració actual; o
 *     * Sortir de la cua amb la regla ExtractMin (Desencua). En aquest cas sabem que el seu cost ja és optimal i l'hem d'afegir al conjunt S
 *       En aquest cas tenim nodstatus[u].cost_g < MAXFLOAT i marquem que v ∈ S establint Node_es_a_S[v] = 1;
 *
 * Llavors, un node arbitrari v pot estar en un dels tres estats següents
 * v ∈ S (S és el conjunt de nodes dels que ja se sap la distància mínima) <==> Node_es_a_S[v] == 1 (notis que, en aquest cas, tenim nodstatus[u].cost_g < MAXFLOAT)
 * v ∉ S  i, a més, v no és a la Cua_Prio_BiHe <==> nodstatus[u].cost_g == MAXFLOAT (notis que, en aquest cas, tenim Node_es_a_S[v] == 0)
 * v ∉ S però v és a la Cua_Prio_BiHe <==> nodstatus[u].cost_g < MAXFLOAT && Node_es_a_S[v] == 0 */
 int Dijkstra(unsigned source, node *nods, node_routing_status *nodstatus, unsigned nnods ){ register unsigned v;
    char Node_es_a_S[nnods];
    for (v=0; v < nnods; v++) { nodstatus[v].cost_g = MAXFLOAT; Node_es_a_S[v] = 0; } // Totes les distàncies a infinit

    Cua_Prio_BH LaCua = { 0, 0 };
    nodstatus[source].cost_g = 0.0; nodstatus[source].node_pare = UINT_MAX; // El node source és l'arrel i, per tant, no té pare
    CPBH_encua(source, nodstatus, &LaCua);

    while(!CPBH_EsBuit(&LaCua)){
        unsigned u = CPBH_desencua(&LaCua, nodstatus);
        Node_es_a_S[u] = 1;
        for(int e=0; e < nods[u].n_arestes; e++){
            v = nods[u].arestes[e].num_node_adjacent;
            if(Node_es_a_S[v]){continue;}
            float cost = nodstatus[u].cost_g + nods[u].arestes[e].temps;
            if(nodstatus[v].cost_g > cost) {
                
                int IsNodeInLaCua = nodstatus[v].cost_g < MAXFLOAT; 
                nodstatus[v].cost_g = cost; 
                nodstatus[v].node_pare = u;
                if(IsNodeInLaCua){
                    CPBH_reencua(v, nodstatus, &LaCua);
                } 
                else{ 
                    int res_encua = CPBH_encua(v, nodstatus, &LaCua);
                    if(res_encua) return 66; 
                }
            }
        } 
    }
    return 0;
}

/***********************************
 * Funcions de cua amb Binary Heap *
 ***********************************/

CPBH_Element CPBH_pare(CPBH_Element Elem, Cua_Prio_BH *BH){ //Retorna el pare de Elem
    CPBH_Element aux;
    if(Elem.level==0){
        printf("El nivell 0 no te pare\n");
        aux.index=0; aux.level=0;
        return aux;
    }
    aux.level=Elem.level-1;
    aux.index=(int)floor(Elem.index/2);
    return aux;
}

CPBH_Element CPBH_left_son(CPBH_Element Elem, Cua_Prio_BH *BH){
    CPBH_Element aux;
    aux.level=Elem.level+1;
    aux.index=2*Elem.index;
    return aux;
}

CPBH_Element CPBH_right_son(CPBH_Element Elem, Cua_Prio_BH *BH){
    CPBH_Element aux;
    aux.level=Elem.level+1;
    aux.index=2*Elem.index+1;
    return aux;
}

int CPBH_EsBuit(Cua_Prio_BH *BH){
    return(BH->nlevels==0 && BH->last_level_size==0);
}

int CPBH_encua(unsigned num_node, node_routing_status *nods, Cua_Prio_BH *BH){
    if(BH->nlevels==59 && BH->last_level_size==dos_elevat(59)){
        printf("Binary Heap ple.\n");
        return 1;
    }
    if(CPBH_EsBuit(BH)){
        BH->Cua_Prio_BH_level[0]=(unsigned *)malloc(sizeof(unsigned));
        BH->Cua_Prio_BH_level[0][0]=num_node;
        BH->nlevels=0;
        BH->last_level_size=1;
        return 0;
    }
    if(BH->last_level_size < dos_elevat(BH->nlevels)){
        BH->Cua_Prio_BH_level[BH->nlevels][BH->last_level_size]=num_node;
        BH->last_level_size++;
    }

    else if(BH->last_level_size == dos_elevat(BH->nlevels)){
        BH->nlevels++;
        BH->last_level_size=1;
        if((BH->Cua_Prio_BH_level[BH->nlevels]=(unsigned *)malloc(dos_elevat(BH->nlevels)
                                                                *sizeof(unsigned)))==NULL){
        printf("Error al reservar un nou nivell del binary heap.\n");
        return 1;
        }
        BH->Cua_Prio_BH_level[BH->nlevels][0]=num_node;
        for(int i=1; i<dos_elevat(BH->nlevels);i++) BH->Cua_Prio_BH_level[BH->nlevels][i]=U_INFINITY;
    }
    else{
        printf("Mida del binary heap incorrecte.\n");
        return 1;
    }

    CPBH_Element actual={BH->nlevels, BH->last_level_size-1}, pare=CPBH_pare(actual,BH);
    while(nods[BH->Cua_Prio_BH_level[actual.level][actual.index]].cost_g < nods[BH->Cua_Prio_BH_level[pare.level][pare.index]].cost_g
         && actual.level>1){ //Fem >1 ja que sino intentara calcular el pare de l'arrel
        CPBH_heapify_up(actual,BH,nods);
        actual=pare;
        pare=CPBH_pare(pare,BH);
    }
    if(nods[BH->Cua_Prio_BH_level[0][0]].cost_g>nods[BH->Cua_Prio_BH_level[actual.level][actual.index]].cost_g) 
    CPBH_heapify_up(actual,BH,nods);

    return 0;
}

unsigned CPBH_desencua(Cua_Prio_BH *BH, node_routing_status *nods){
    if(BH->nlevels==0 && BH->last_level_size==1){
        unsigned des=BH->Cua_Prio_BH_level[0][0];
        BH->last_level_size=0;
        BH->Cua_Prio_BH_level[0][0]=U_INFINITY;
        return des;
    }
    if(BH->last_level_size==1 && BH->nlevels==1){
        unsigned d=BH->Cua_Prio_BH_level[0][0];
        BH->Cua_Prio_BH_level[0][0]=BH->Cua_Prio_BH_level[1][0];
        BH->Cua_Prio_BH_level[1][0]=U_INFINITY;
        BH->nlevels=0;
        BH->last_level_size=1;
        return d;
    }
    unsigned desencuat=BH->Cua_Prio_BH_level[0][0];
    BH->Cua_Prio_BH_level[0][0]=BH->Cua_Prio_BH_level[BH->nlevels][BH->last_level_size-1];
    
    BH->Cua_Prio_BH_level[BH->nlevels][BH->last_level_size-1]=U_INFINITY;
    
    if(BH->last_level_size==1){
        if(BH->nlevels==1){BH->nlevels--;}
        else{BH->nlevels--;
        BH->last_level_size=dos_elevat(BH->nlevels);}
        free(BH->Cua_Prio_BH_level[BH->nlevels+1]);
    
    }
    else BH->last_level_size--;

    CPBH_Element actual={0,0}; 

    CPBH_Element fill=fill_cost_minim(actual,BH,nods);
    int ret=0;
    while(nods[BH->Cua_Prio_BH_level[actual.level][actual.index]].cost_g > nods[BH->Cua_Prio_BH_level[fill.level][fill.index]].cost_g
         && actual.level<BH->nlevels-1){
        CPBH_heapify_down(actual,BH,nods);
        actual=fill;
        fill=fill_cost_minim(fill,BH,nods);
        if(fill.index==BH->last_level_size && fill.level==BH->nlevels){
            ret=1;
            break;
        }
    }
    if(ret==1) return desencuat;
    else{
        CPBH_Element f=fill_cost_minim(actual,BH,nods);
        if(nods[BH->Cua_Prio_BH_level[f.level][f.index]].cost_g<nods[BH->Cua_Prio_BH_level[actual.level][actual.index]].cost_g) 
            CPBH_heapify_down(actual,BH,nods);
        
        return desencuat;
    }
}

void CPBH_reencua(unsigned num_node, node_routing_status *nods, Cua_Prio_BH *BH){//el num_node només disminueix
    
    CPBH_Element actual=CPBH_LookUp(num_node,BH);
    if(actual.level>0){
        CPBH_Element pare=CPBH_pare(actual,BH);

        while(nods[BH->Cua_Prio_BH_level[actual.level][actual.index]].cost_g < nods[BH->Cua_Prio_BH_level[pare.level][pare.index]].cost_g
            && actual.level>1){ //Fem >1 ja que sino intentara calcular el pare de l'arrel
            CPBH_heapify_up(actual,BH,nods);
            actual=pare;
            pare=CPBH_pare(pare,BH);
        }
        if(nods[BH->Cua_Prio_BH_level[0][0]].cost_g>nods[BH->Cua_Prio_BH_level[actual.level][actual.index]].cost_g) 
        CPBH_heapify_up(actual,BH,nods);
    }
}

CPBH_Element CPBH_LookUp(unsigned num_node, Cua_Prio_BH *BH){ //Busca el node dins de l'arbre, semblant al buscapunt;
    int index=1;                                              
    CPBH_Element Elem;                                        
                                         
    for(int i=0; i<BH->nlevels; i++){
        for(int j=0; j<index; j++){
            if(BH->Cua_Prio_BH_level[i][j]==num_node){
                Elem.level=i;
                Elem.index=j;
                return Elem;
            }
        }
        index=2*index;
    }

    for(int j=0; j<BH->last_level_size;j++){
        if(BH->Cua_Prio_BH_level[BH->nlevels][j]==num_node){
            Elem.level=BH->nlevels;
            Elem.index=j;
            return Elem;
        }
    }
    printf("No s'ha trobat l'element demanat");
    Elem.index=0; Elem.level=0;
    return Elem;
}

void CPBH_heapify_down(CPBH_Element Pare, Cua_Prio_BH *BH, node_routing_status *nods){

    CPBH_Element fill_HD=fill_cost_minim(Pare, BH, nods);

    CPBH_heapify_up(fill_HD, BH, nods);

}

void CPBH_heapify_up(CPBH_Element Fill, Cua_Prio_BH *BH, node_routing_status *nods){
    CPBH_Element pare;
    pare=CPBH_pare(Fill,BH);
    unsigned node_aux=BH->Cua_Prio_BH_level[Fill.level][Fill.index], 
    node_pare=BH->Cua_Prio_BH_level[pare.level][pare.index];

    BH->Cua_Prio_BH_level[pare.level][pare.index]=node_aux;
    BH->Cua_Prio_BH_level[Fill.level][Fill.index]=node_pare;

} 

int dos_elevat(int n){//Calcula 2^n
    int ret=1;
    for(int i=0; i<n; i++) ret=2*ret;
    return ret;
}

CPBH_Element fill_cost_minim(CPBH_Element Pare,Cua_Prio_BH *BH,node_routing_status *nods){ //retorna el fill minim de Pare
    CPBH_Element fill_D=CPBH_right_son(Pare, BH),fill_E=CPBH_left_son(Pare,BH);
    if(BH->Cua_Prio_BH_level[fill_D.level][fill_D.index]==U_INFINITY) return fill_E;
    if(BH->Cua_Prio_BH_level[fill_E.level][fill_E.index]==U_INFINITY) return fill_D;

    
    if(nods[BH->Cua_Prio_BH_level[fill_D.level][fill_D.index]].cost_g<nods[BH->Cua_Prio_BH_level[fill_E.level][fill_E.index]].cost_g)
        return fill_D;
    else return fill_E;
}

/* FUNCIO AUXILIAR PER IMRMIMIR EL BINARY HEAP*/
void imprimirBH(Cua_Prio_BH BH,node_routing_status *nods){
    if(BH.last_level_size==0 && BH.nlevels==0){
        printf("BH buit!.\n");
        printf("\nNivells: %d, Nodes ultim nivell: %lu\n",BH.nlevels,BH.last_level_size);
        return;
    }
    int index_max=1;
    for(int i=0; i<BH.nlevels; i++){
        for(int j=0; j<index_max;j++){
            printf("%u (%lf) - ",BH.Cua_Prio_BH_level[i][j],nods[BH.Cua_Prio_BH_level[i][j]].cost_g);
        }
        printf("\n");
        index_max=2*index_max;
    }
    for(int k=0; k<BH.last_level_size; k++) printf("%u (%lf) - ",BH.Cua_Prio_BH_level[BH.nlevels][k],nods[BH.Cua_Prio_BH_level[BH.nlevels][k]].cost_g);
    printf("\nNivells: %d, Nodes ultim nivell: %lu\n",BH.nlevels,BH.last_level_size);
}