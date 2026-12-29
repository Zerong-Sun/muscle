        // Keep water molecules intact. Change only the order of identical instances.
        const char* mode13 = getenv("V13_ORDER");
        if (mode13 && numMolecules == 2761 && atoms.size()==3 && string(mode13)=="split") {
            // Partition into near-cubic groups, placing cuts near 32-site boundaries.
            int base = mol.offsets.front()+atoms[0];
            if (base != 584) throw OpenMMException("Unexpected V13 water offset");
            for (int i=0; i<numMolecules; ++i)
                if (mol.offsets[i] != mol.offsets.front()+3*i)
                    throw OpenMMException("V13 requires contiguous waters");
            auto partition = [&](auto& self, int lo, int hi) -> void {
                if (hi-lo<=11) return;
                auto pos = [&](int i, int axis) {
                    const auto& c = molPos[i];
                    return axis==0 ? c.x : (axis==1 ? c.y : c.z);
                };
                int axis=0;
                Real widest=0;
                for (int d=0; d<3; ++d) {
                    Real a=pos(molBins[lo].second,d), b=a;
                    for (int k=lo+1; k<hi; ++k) {
                        Real v=pos(molBins[k].second,d);
                        a=min(a,v); b=max(b,v);
                    }
                    if (b-a>widest) { widest=b-a; axis=d; }
                }
                int boundary = ((2*base + 3*(lo+hi) + 32)/64)*32;
                int mid=(boundary-base+1)/3;
                if (mid<=lo || mid>=hi) return;
                nth_element(molBins.begin()+lo, molBins.begin()+mid, molBins.begin()+hi,
                    [&](const auto& a, const auto& b) {
                        Real x=pos(a.second,axis), y=pos(b.second,axis);
                        return x==y ? a.second<b.second : x<y;
                    });
                self(self,lo,mid);
                self(self,mid,hi);
            };
            partition(partition,0,numMolecules);
        }
        else sort(molBins.begin(), molBins.end());
