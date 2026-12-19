/* Combine the indicator with cribs and a proposed pre-press message
 * position. One menu for each proposed start. Rows in disp are the
 * actual post-step displays, unaffected by the choice of rings.
 * 'allowed' is a bitset over negative ring values, full or restricted.
 * The returned id is the start-index and negative rings. Conversion back
 * to real settings and independent checking are performed in Python. */
#include "menu.c"
API int anchor(const U *scr, const U *disp, int n, int keys, const W *allowed,
    const U *all_edges, int edges, const U *all_order, const U *all_loop,
    Hit *hits,int cap){
    State s;
    memset(&s,0,sizeof(s)); memset(s.p,255,26);s.hits=hits;s.cap=cap;
    for(int k=0;k<keys;k++){
        const U *d=disp+3*n*k, *ed=all_edges+3*edges*k;
        const U *ord=all_order+27*k, *loop=all_loop+(edges+1)*k;
        memset(s.deg,0,sizeof(s.deg));s.ne=ord[0];if(!s.ne)continue;
        for(int j=0;j<edges;j++){
            int a=ed[3*j],b=ed[3*j+1];
            s.other[a][s.deg[a]]=b;s.pos[a][s.deg[a]++]=j;
            s.other[b][s.deg[b]]=a;s.pos[b][s.deg[b]++]=j;
        }
        memcpy(s.order,ord+1,s.ne);s.root=s.order[0];
        s.looplen=loop[0];memcpy(s.loop,loop+1,s.looplen);
        if(!s.looplen)largest_tree(&s);
        for(int lm=0;lm<676;lm++){
            int l=lm/26,m=lm%26;
            W active=allowed[lm];
            if(!active)continue;
            int first=__builtin_ctz(active);
            for(int j=0;j<edges;j++){
                const U *p=d+3*ed[3*j+2];
                int row=(((l+p[0])%26*26+(m+p[1])%26)*52+p[2]+first);
                s.r[j]=scr+row*32;
            }
            int r=first;
            while(active){
                active&=active-1;
                s.id=k*17576+lm*26+r;
                W mask=candidates(&s);
                while(mask){
                    int b=__builtin_ctz(mask);mask&=mask-1;
                    s.k=s.pairs=0;memset(s.p,255,26);
                    if(assign(&s,s.root,b)&&propagate(&s,0))extend(&s,1);
                    if(s.nhit>cap)return s.nhit;
                }
                if(!active)break;
                int nr=__builtin_ctz(active);
                for(int j=0;j<edges;j++)s.r[j]+=(nr-r)*32;
                r=nr;
            }
        }
    }
    return s.nhit;
}

