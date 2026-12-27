// Single-thread audit instrument. Never linked to timed plugins.
static constexpr int auditN=8867;
static unsigned long long pairs[(auditN*auditN+63)/64]={};
static int duplicates;
static inline void mark(int i,int j){
    const int p=std::min(i,j)*auditN+std::max(i,j);
    const auto bit=1ull<<(p%64);
    duplicates+=(pairs[p/64]&bit)!=0;
    pairs[p/64]|=bit;
}
extern "C" unsigned long long* resetPairs(){
    std::fill_n(pairs,(auditN*auditN+63)/64,0ull);
    duplicates=0;
    return pairs;
}
extern "C" int duplicatesFound(){return duplicates;}
static int stats[4];
static void decision(bool b){
    stats[2]+=(stats[0]>0 && (int)b!=stats[3]);
    stats[0]++;
    stats[1]+=b;
    stats[3]=(int)b;
}
extern "C" int* counts(){return stats;}
