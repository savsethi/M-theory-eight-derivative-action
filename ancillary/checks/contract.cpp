#include <iostream>
#include <string>
#include <set>
#include <map>
#include <vector>
#include <algorithm>
#include <cassert>
using namespace std;
using I=__int128_t;
using T=map<string,I>;
struct Factor{string word;T items;};
Factor join(const Factor&A,const Factor&B){
    vector<int>a,b,c,d;
    string w;
    for(int i=0;i<A.word.size();i++){
        auto j=B.word.find(A.word[i]);
        if(j!=string::npos){a.push_back(i);b.push_back(j);}
        else{w+=A.word[i];c.push_back(i);}
    }
    for(int i=0;i<B.word.size();i++)if(A.word.find(B.word[i])==string::npos){d.push_back(i);w+=B.word[i];}
    auto part=[](string const&s,vector<int>const&v){string t;for(int i:v)t+=s[i];return t;};
    map<string,vector<pair<string,I>>> right;
    for(auto &[u,y]:B.items)right[part(u,b)].push_back({part(u,d),y});
    T r;
    for(auto &[u,x]:A.items){
        auto k=part(u,a);
        auto it=right.find(k);
        if(it==right.end())continue;
        I f=count(k.begin(),k.end(),char(0))%2?-x:x;
        auto l=part(u,c);
        for(auto &[v,y]:it->second)r[l+v]+=f*y;
    }
    for(auto it=r.begin();it!=r.end();)if(!it->second)it=r.erase(it);else ++it;
    return {w,r};
}
void print(I x){if(x<0){cout<<'-';x=-x;}if(x>=10)print(x/10);cout<<char(48+x%10);}
int main(){
    T R,G;
    for(T*tab:{&R,&G}){
        int n;cin>>n;
        while(n--){
            string s;int val;for(int i=0;i<4;i++){cin>>val;s+=char(val);}
            cin>>val;(*tab)[s]=val;
        }
    }
    int n,m;
    while(cin>>n>>m){
        vector<Factor> f;string s;
        for(int i=0;i<n;i++){cin>>s;assert(set<char>(s.begin(),s.end()).size()==4);f.push_back({s,i<m?R:G});}
        while(f.size()>1){
            pair<int,int> best={-1,0};int u=0,v=1;
            for(int i=0;i<f.size();i++)for(int j=i+1;j<f.size();j++){
                int k=0;for(char c:f[i].word)k+=f[j].word.find(c)!=string::npos;
                pair<int,int> score={k,-int(f[i].items.size()*f[j].items.size())};
                if(score>best){u=i;v=j;best=score;}
            }
            f[u]=join(f[u],f[v]);f.erase(f.begin()+v);
        }
        assert(f[0].word.empty());print(f[0].items[""]);cout<<'\n';
    }
}
