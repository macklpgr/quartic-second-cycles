// Independent enumeration by port matchings and degree completion on the cycle.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using Pair=array<int,2>;
int n,ports[3][6],pt[4],word[12][2],leftover[4];
vector<Pair> options[3];
long long words,success;
bool cycle(Pair *p){
    int deg[12]={};
    for(int i=0;i<3;i++)for(int j:p[i])if(++deg[j]>2)return false;
    for(int initial:{0,1}){
        int prev=initial,k=3;
        for(int i=0;i<n;i++){
            prev=2-deg[i]-prev;
            if(prev<0||prev>1)break;
            if(prev)p[k++]={i,(i+1)%n};
            if(i==n-1&&prev==initial){
                assert(k==n);
                int seen=1;
                for(int b=0;b<n;b++)for(int a=0;a<n;a++){
                    int edge=(1<<p[a][0])|(1<<p[a][1]);
                    if(seen&edge)seen|=edge;
                }
                if(seen==(1<<n)-1)return true;
            }
        }
    }
    return false;
}
int mate[3][6];
bool verify(){
    for(auto a:options[0])for(auto b:options[1])for(auto c:options[2]){
        Pair chosen[3]={a,b,c},e[16];
        bool possible=true;
        for(int i=0;i<3;i++){
            if(mate[i][chosen[i][0]]==chosen[i][1])possible=false;
            for(int j:{0,1})e[i][j]=ports[i][chosen[i][j]];
        }
        if(!possible||!cycle(e))continue;
        // A witness fails for a completion only if it forbids one of these port pairs.
        for(int i=0;i<3;i++){
            int x=chosen[i][0],y=chosen[i][1];
            if(mate[i][x]!=-1||mate[i][y]!=-1)continue;
            mate[i][x]=y;mate[i][y]=x;
            bool ok=verify();
            mate[i][x]=mate[i][y]=-1;
            if(!ok)return false;
        }
        return true;
    }
    return false;
}
void run(int d,int top){
    if(d<n){
        for(int i=0;i<4;i++)for(int j=i;j<4;j++){
            if(i>top+1&&i!=3)continue;
            if(j>max(top,i)+1&&j!=3)continue;
            if(n>9&&d==0&&j!=3)continue;
            if(n==10&&i==3)continue;
            --leftover[i];--leftover[j];
            if(leftover[i]>=0&&leftover[j]>=0){
                word[d][0]=i;word[d][1]=j;
                run(d+1,max(top,j==3?i:j));
            }
            ++leftover[i];++leftover[j];
        }
        return;
    }
    words++;
    for(int i=0;i<4;i++)pt[i]=0;
    for(int d=0;d<n;d++)for(int c:word[d])if(c!=3)ports[c][pt[c]++]=d;
    for(int c=0;c<3;c++){
        options[c].clear();
        for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)if(ports[c][i]!=ports[c][j])options[c].push_back({i,j});
    }
    if(verify())success++;
    else if(words-success<=3){for(int d=0;d<n;d++)cout<<word[d][0]<<word[d][1]<<' ';cout<<endl;}
}
int main(){
    for(auto &a:mate)for(int &i:a)i=-1;
    for(n=9;n<=10;n++){
        words=success=0;
        leftover[0]=leftover[1]=leftover[2]=6;leftover[3]=2*n-18;
        run(0,-1);
        cout<<n<<" vertices: "<<words<<" words "<<success<<" verified"<<endl;
    }
}
