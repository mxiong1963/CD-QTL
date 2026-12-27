#include <cstdio>
#include <vector>
#include <cassert>
#include <cstdlib>
using namespace std;
int main(){
 char row[256]; fgets(row,256,stdin); int r,c,n;scanf("%d %d %d\n",&r,&c,&n);assert(r==38943&&c==230786);
 vector<int> group(c);auto file=fopen("groups","r");for(int&i:group)assert(fscanf(file,"%d",&i)==1);
 vector<int> m(3*133*r);
 for(int i=0;i<n;i++){
 assert(fgets(row,256,stdin));char*p=row;int a=strtol(p,&p,10)-1,b=strtol(p,&p,10)-1,v=strtol(p,&p,10);
 int j=group.at(b);m.at(j%133*r+a)+=v;if(j>=133)m.at(j*r+a)+=v;
 }
 fwrite(m.data(),4,m.size(),stdout);
}
