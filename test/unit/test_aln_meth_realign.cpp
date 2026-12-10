#include "doctest/doctest.h"
#include "aln/aln_meth_realign.h"
#include "stderr_capture.h"
#include "bwa.h"
#include "ksw.h"
#include "meth_model.h"
#include <algorithm>
#include <climits>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
namespace ba = bwa_aln;
struct Ref {
    bntseq_t bns = {};
    bntann1_t ann = {};
    std::vector<uint8_t> pac;
    ba::aln_meth_ref_t ref;
    explicit Ref(const std::vector<uint8_t> &bases) : pac(bases.size()/4+1, 0) {
        ann.len = (int)bases.size(); bns.l_pac = bases.size(); bns.n_seqs = 1; bns.anns = &ann;
        for (size_t i=0;i<bases.size();++i) pac[i/4] |= bases[i] << ((~i&3)*2);
        ref.bns=&bns; ref.pac=pac.data();
    }
};
// Exhaustive legal M/I/D histories, independent of ksw and certificate implementation.
int oracle(const std::vector<uint8_t> &q, const std::vector<uint8_t> &t, const int8_t *mat,
           int r=0, int x=0, int state=0, int m=5) {
    if (r==(int)q.size() && x==(int)t.size()) return 0;
    int best=INT_MIN/4;
    if(r<(int)q.size() && x<(int)t.size())
        best=mat[t[x]*m+q[r]]+oracle(q,t,mat,r+1,x+1,0,m);
    if(r<(int)q.size() && state!=2)
        best=std::max(best,-(state==1?1:6)+oracle(q,t,mat,r+1,x,1,m));
    if(x<(int)t.size() && state!=1)
        best=std::max(best,-(state==2?1:6)+oracle(q,t,mat,r,x+1,2,m));
    return best;
}
int cigar_score(const std::vector<uint8_t>&q,const std::vector<uint8_t>&t,const int8_t*mat,int m,
                const std::vector<uint32_t>&cigar) {
    size_t r=0,x=0;int score=0;
    for(uint32_t c:cigar) {
        int n=c>>4,op=c&15;
        if(op==0) for(int i=0;i<n;++i) { REQUIRE(r<q.size()); REQUIRE(x<t.size()); score+=mat[t[x++]*m+q[r++]]; }
        else { REQUIRE((op==1||op==2)); score-=5+n; if(op==1)r+=n;else x+=n; }
    }
    CHECK(r==q.size());CHECK(x==t.size());return score;
}
}
TEST_SUITE_BEGIN("unit/aln_meth_realign");
TEST_CASE("aln_realign: tiny independent reward oracle and scalar dispatcher parity") {
    for(int mode : {MEM_METH_SCORING_COLLAPSED,MEM_METH_SCORING_GENOMIC,MEM_METH_SCORING_NEUTRAL}) {
        ba::aln_meth_opt_t mo;mo.m.meth_scoring=mode;ba::aln_meth_opt_finish(&mo);
        for(int bits=0;bits<64;++bits) {
            std::vector<uint8_t> q(3),t(3);
            for(int i=0;i<3;++i){q[i]=(bits>>i&1)?3:1;t[i]=(bits>>(i+3)&1)?3:1;}
            Ref ref(t);ba::aln_meth_candidate_t c{0,0,1,0,3};ba::aln_meth_alignment_t a;
            REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),3,0,0,&a)==ba::aln_meth_eval_status::ok);
            CHECK(a.reward==oracle(q,t,mo.mat_ot));
            CHECK(a.reward==cigar_score(q,t,mo.mat_ot,5,a.raw_cigar));
            int n=0;uint32_t*raw=nullptr;
            CHECK(a.reward==ksw_global2_scalar_ref(3,q.data(),3,t.data(),5,mo.mat_ot,5,1,5,1,3,&n,&raw));
            const std::vector<uint32_t> expected(raw,raw+n);free(raw);CHECK(a.raw_cigar==expected);
        }
    }
}
TEST_CASE("aln_realign: opposing gaps escape zero net delta hint") {
    std::vector<uint8_t> q,t;
    uint32_t seed=3197;
    for(int i=0;i<80;++i){seed=seed*1664525u+1013904223u;t.push_back(seed>>30);}
    q=t;q.insert(q.begin()+15,8,0);q.erase(q.begin()+60,q.begin()+68);
    Ref ref(t);ba::aln_meth_opt_t mo;mo.m.meth_scoring=MEM_METH_SCORING_GENOMIC;ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_alignment_t a;ba::aln_meth_candidate_t c{0,0,1,0,(int64_t)t.size()};
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),(int)q.size(),0,0,&a)==ba::aln_meth_eval_status::ok);
    int n=0;uint32_t*raw=nullptr;
    int exact=ksw_global2_scalar_ref(q.size(),q.data(),t.size(),t.data(),5,mo.mat_ot,5,1,5,1,80,&n,&raw);
    int narrow=ksw_global(q.size(),q.data(),t.size(),t.data(),5,mo.mat_ot,5,1,3,nullptr,nullptr);
    CHECK(exact>narrow);CHECK(a.band>3);
    CHECK(a.reward==exact);CHECK(a.raw_cigar==std::vector<uint32_t>(raw,raw+n));free(raw);
    CHECK(a.reward==cigar_score(q,t,mo.mat_ot,5,a.raw_cigar));
}
TEST_CASE("aln_realign: terminal normalization contig checks and resource refusal") {
    std::vector<uint8_t> t(30,0),q(40,0);Ref ref(t);ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_candidate_t c{0,0,1,0,30};ba::aln_meth_alignment_t a;
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),40,10,0,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.reward==30-15);CHECK(a.raw_cigar!=a.cigar);
    CHECK(a.rb==0);CHECK(a.re==30);
    // reward 30-15 = 30 matches and one 10-base gap (open 5 + 10 x extend 1): the 10 extra query
    // bases form one terminal insertion, displayed as a soft clip at the same end.
    const std::vector<uint32_t> ins_tail{30u<<4,10u<<4|1},ins_head{10u<<4|1,30u<<4};
    REQUIRE((a.raw_cigar==ins_tail||a.raw_cigar==ins_head));
    CHECK(a.cigar==(a.raw_cigar==ins_tail ? std::vector<uint32_t>{30u<<4,10u<<4|4}
                                          : std::vector<uint32_t>{10u<<4|4,30u<<4}));
    c.re=31;CHECK(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),40,0,0,&a)==ba::aln_meth_eval_status::invalid_input);
    c.re=30;CHECK(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),INT_MAX,0,0,&a)==ba::aln_meth_eval_status::invalid_input);
    std::vector<uint8_t> huge(20000,0);Ref large(huge);c.re=20000;
    CHECK(ba::aln_meth_realign_window(large.ref,mo,c,huge.data(),20000,0,0,&a)==ba::aln_meth_eval_status::ok);
    mo.m.meth_context=METH_CTX_CPG;
    {
        bwa_tests::StderrCapture capture;
        CHECK(ba::aln_meth_realign_window(large.ref,mo,c,huge.data(),20000,0,0,&a)==ba::aln_meth_eval_status::resource_error);
        CHECK(capture.text().find("ERROR: --meth candidate realignment:") != std::string::npos);
    }
    { // quiet: the same status, for a caller that recovers from it, without the ERROR line
        bwa_tests::StderrCapture capture;
        CHECK(ba::aln_meth_realign_window(large.ref,mo,c,huge.data(),20000,0,0,&a,-1,nullptr,-1,true)
              ==ba::aln_meth_eval_status::resource_error);
        CHECK(capture.text().empty());
    }
}

TEST_CASE("aln_realign: unequal tiny windows match independent oracle") {
    ba::aln_meth_opt_t mo;
    mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;
    ba::aln_meth_opt_finish(&mo);
    for(int qn=1;qn<=4;++qn) for(int tn=1;tn<=4;++tn) {
        std::vector<uint8_t> q(qn),t(tn);
        for(int i=0;i<qn;++i)q[i]=(i+1)%4;
        for(int i=0;i<tn;++i)t[i]=i%4;
        Ref ref(t);ba::aln_meth_alignment_t a;ba::aln_meth_candidate_t c{0,1,1,0,tn};
        REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),qn,0,0,&a)==ba::aln_meth_eval_status::ok);
        CHECK(a.reward==oracle(q,t,mo.mat_ot));
        CHECK(a.reward==cigar_score(q,t,mo.mat_ot,5,a.raw_cigar));
    }
}
TEST_CASE("aln_realign: CpG full-band fallback includes outside-window neighbors") {
    std::vector<uint8_t> t={0,1,2,3,1,0,2,0},q={3,2,3,3,0,2};
    Ref ref(t);ba::aln_meth_opt_t mo;mo.m.meth_context=METH_CTX_CPG;
    mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_candidate_t c{0,0,1,1,7};ba::aln_meth_alignment_t a;
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),q.size(),0,0,&a)==ba::aln_meth_eval_status::ok);
    std::vector<uint8_t> labeled={METH_C5,METH_G6,3,1,0,2};
    int n=0;uint32_t*raw=nullptr;
    CHECK(a.band==6);
    CHECK(a.reward==ksw_global2_scalar_ref(6,q.data(),6,labeled.data(),7,mo.mat7_ot,5,1,5,1,6,&n,&raw));
    CHECK(a.raw_cigar==std::vector<uint32_t>(raw,raw+n));free(raw);
    CHECK(a.reward==cigar_score(q,labeled,mo.mat7_ot,7,a.raw_cigar));
    // The G just inside the window has its CpG C immediately outside it.
    c.rb=2;c.re=7;q={0,3,1,0,2};
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),q.size(),0,0,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.reward==1); // four matches and -3 G/A, not freed for OT
}
TEST_CASE("aln_realign: trailing and leading deletions adjust display coordinates") {
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    std::vector<uint8_t> t(40,0),q(30,0);Ref ref(t);
    ba::aln_meth_alignment_t a;ba::aln_meth_candidate_t c{0,1,1,0,40};
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),q.size(),0,10,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.reward==15);
    CHECK(a.re-a.rb==30);
    CHECK(a.rb==10); // ksw's deterministic tie places the deletion at the leading end
    CHECK(a.re==40);
    CHECK(a.reward==cigar_score(q,t,mo.mat_ot,5,a.raw_cigar));
    std::vector<uint8_t> leading(10,2);leading.insert(leading.end(),30,0);Ref ref2(leading);
    REQUIRE(ba::aln_meth_realign_window(ref2.ref,mo,c,q.data(),q.size(),0,10,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.rb==10);CHECK(a.re==40);CHECK(a.reward==15);
    std::vector<uint8_t> trailing(30,0);trailing.insert(trailing.end(),10,2);Ref ref3(trailing);
    REQUIRE(ba::aln_meth_realign_window(ref3.ref,mo,c,q.data(),q.size(),0,10,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.rb==0);CHECK(a.re==30);CHECK(a.reward==15);
}
TEST_CASE("aln_realign: original ambiguity overrides packed fill in every chemistry matrix") {
    Ref ref({0,1,2,3});
    bntamb1_t ambiguity = {}; ambiguity.offset=1; ambiguity.len=2;
    ref.bns.n_holes=1; ref.bns.ambs=&ambiguity;
    for (int scoring : {MEM_METH_SCORING_COLLAPSED, MEM_METH_SCORING_GENOMIC, MEM_METH_SCORING_NEUTRAL})
        for (int context : {METH_CTX_ALL, METH_CTX_CPG})
            for (int hyp : {0,1}) for (int strand : {0,1}) {
                ba::aln_meth_opt_t mo; mo.m.meth_scoring=scoring; mo.m.meth_context=context;
                ba::aln_meth_opt_finish(&mo);
                const std::vector<uint8_t> query={0,1,2,3};
                ba::aln_meth_candidate_t c{0,strand,hyp,0,4}; ba::aln_meth_alignment_t a;
                REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,query.data(),4,0,0,&a)==ba::aln_meth_eval_status::ok);
                CHECK(a.reward==0); // +1, -1, -1, +1; random PAC fill must not match.
                CHECK(a.raw_cigar==std::vector<uint32_t>{4u<<4});
            }
}

TEST_CASE("aln_realign: retained ungapped cost bounds converted mismatches independently of N fills") {
    // Exhaustive length-three columns over A/C/G/T/N; ambiguity fills are independent.
    for (int scoring : {MEM_METH_SCORING_COLLAPSED,MEM_METH_SCORING_GENOMIC,MEM_METH_SCORING_NEUTRAL})
        for (int context : {METH_CTX_ALL,METH_CTX_CPG}) for (int hyp : {0,1}) {
            ba::aln_meth_opt_t mo; mo.m.meth_scoring=scoring; mo.m.meth_context=context;
            ba::aln_meth_opt_finish(&mo);
            const int m=context==METH_CTX_CPG?7:5;
            const int8_t *mat=context==METH_CTX_CPG?(hyp?mo.mat7_ot:mo.mat7_ob):(hyp?mo.mat_ot:mo.mat_ob);
            for (int code=0;code<15625;++code) {
                int rest=code, strict=0,converted=0;
                for (int k=0;k<3;++k) {
                    const int q=rest%5; rest/=5;
                    const int r=rest%5; rest/=5;
                    strict += q==4 || r==4 || mat[r*m+q]<0;
                    const int from=hyp?1:2, to=hyp?3:0;
                    const int cq=q==from?to:q;
                    // An N's converted PAC fill can differ from the original in any way.
                    const int cr=r==4?(k+code)%4:(r==from?to:r);
                    converted += cq==4 || cq!=cr;
                }
                if (strict<=1) CHECK(converted<=1);
            }
        }
}

TEST_CASE("aln_realign: ambiguous query uses stock ambiguity reward without becoming a match") {
    Ref ref({0,1,2,3});std::vector<uint8_t> q={0,4,2,3};
    ba::aln_meth_opt_t mo;ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_candidate_t c{0,0,1,0,4};ba::aln_meth_alignment_t a;
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),q.size(),0,0,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.reward==2); // three +1 matches and the existing -1 ambiguous cell
    q[0]=5;
    CHECK(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),q.size(),0,0,&a)==ba::aln_meth_eval_status::invalid_input);
    c.rb=3;c.re=3;q[0]=0;
    CHECK(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),q.size(),0,0,&a)==ba::aln_meth_eval_status::invalid_input);
}

TEST_CASE("aln_realign: wide dispatcher calls execute existing SIMD when tier supports it") {
    std::vector<uint8_t> q(150,0),t(150,2);Ref ref(t);
    ba::aln_meth_opt_t mo;mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_candidate_t c{0,0,1,0,150};ba::aln_meth_alignment_t a;
    const unsigned long before=ksw_g2_wave_exec_count();
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),q.size(),0,0,&a)==ba::aln_meth_eval_status::ok);
    const int w16=ksw_g2_wave16_wmin(),w32=ksw_g2_wave_wmin();
    if(w16>0&&w32>0&&a.band>=std::max(w16,w32))CHECK(ksw_g2_wave_exec_count()>before);
    int n=0;uint32_t*raw=nullptr;
    CHECK(a.reward==ksw_global2_scalar_ref(150,q.data(),150,t.data(),5,mo.mat_ot,5,1,5,1,150,&n,&raw));
    CHECK(a.raw_cigar==std::vector<uint32_t>(raw,raw+n));free(raw);
}

TEST_CASE("aln_realign: m7 full fallback matches independent oracle without SIMD") {
    for(int mode:{MEM_METH_SCORING_GENOMIC,MEM_METH_SCORING_NEUTRAL})
    for(int hyp:{0,1}) for(int bits=0;bits<64;++bits) {
        std::vector<uint8_t> target={1,2,1,0},query(4);
        for(int k=0;k<4;++k) query[k]=(bits>>(k*2))&3;
        Ref ref(target);ba::aln_meth_opt_t mo;mo.m.meth_context=METH_CTX_CPG;mo.m.meth_scoring=mode;
        ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_candidate_t candidate{0,0,hyp,0,4};ba::aln_meth_alignment_t a;
        const unsigned long before=ksw_g2_wave_exec_count();
        REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,candidate,query.data(),4,0,0,&a)==ba::aln_meth_eval_status::ok);
        CHECK(ksw_g2_wave_exec_count()==before);CHECK(a.band==4);
        const std::vector<uint8_t> labeled={METH_C5,METH_G6,1,0};
        const int8_t *mat=hyp?mo.mat7_ot:mo.mat7_ob;
        CHECK(a.reward==oracle(query,labeled,mat,0,0,0,7));
        CHECK(a.reward==cigar_score(query,labeled,mat,7,a.raw_cigar));
        int n=0;uint32_t *raw=nullptr;
        CHECK(a.reward==ksw_global2_scalar_ref(4,query.data(),4,labeled.data(),7,mat,5,1,5,1,4,&n,&raw));
        CHECK(a.raw_cigar==std::vector<uint32_t>(raw,raw+n));free(raw);
    }
}

TEST_CASE("aln_realign: m7 context cannot borrow contig neighbors or original N runs") {
    Ref ref({1,2,1,2});bntann1_t anns[2]={};anns[0].len=1;anns[1].offset=1;anns[1].len=3;
    ref.bns.anns=anns;ref.bns.n_seqs=2;
    ba::aln_meth_opt_t mo;mo.m.meth_context=METH_CTX_CPG;mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;
    ba::aln_meth_opt_finish(&mo);ba::aln_meth_alignment_t a;
    uint8_t t=3,g=0,n=4;
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,{0,0,1,0,1},&t,1,0,0,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.reward==-3); // terminal C cannot borrow the next contig's initial G
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,{1,1,0,1,2},&g,1,0,0,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.reward==-3); // initial G cannot borrow preceding contig C
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,{1,0,1,2,3},&t,1,0,0,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.reward==0); // true same-contig partner beyond window
    bntamb1_t ambiguous={};ambiguous.offset=3;ambiguous.len=1;ambiguous.amb='N';
    ref.bns.ambs=&ambiguous;ref.bns.n_holes=1;
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,{1,0,1,2,3},&t,1,0,0,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.reward==-3); // PAC G is inside an original N run
    REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,{1,0,1,2,3},&n,1,0,0,&a)==ba::aln_meth_eval_status::ok);
    CHECK(a.reward==-1); // original query ambiguity uses the N matrix column
}

TEST_CASE("aln_realign: equal-length windows match the full-band DP on both sides of the ungapped bound") {
    // An equal-length window whose ungapped reward beats every gapped path skips the DP; every
    // other window (rewards at or below the bound, or a gapped optimum) runs it. Both must give
    // the full-band scalar DP's reward and CIGAR, and hand back the window they aligned against.
    const int len=40;
    int n_fast=0,n_dp=0,n_gapped=0;
    for(int context:{METH_CTX_ALL,METH_CTX_CPG})
    for(int scoring:{MEM_METH_SCORING_GENOMIC,MEM_METH_SCORING_NEUTRAL})
    for(int hyp:{0,1}) {
        ba::aln_meth_opt_t mo;mo.m.meth_context=context;mo.m.meth_scoring=scoring;ba::aln_meth_opt_finish(&mo);
        const int m=context==METH_CTX_CPG?7:5;
        const int8_t *mat=m==7?(hyp?mo.mat7_ot:mo.mat7_ob):(hyp?mo.mat_ot:mo.mat_ob);
        std::vector<uint8_t> t;uint32_t seed=7919u+hyp;
        for(int i=0;i<len;++i){seed=seed*1664525u+1013904223u;t.push_back(seed>>30);}
        Ref ref(t);
        std::vector<std::vector<uint8_t>> queries;
        for(int k=0;k<=8;++k) { // k strict mismatches: A->C, C->G, G->T, T->A are never conversions
            std::vector<uint8_t> q=t;
            for(int j=0;j<k;++j) q[3+4*j]=(q[3+4*j]+1)&3;
            queries.push_back(q);
        }
        std::vector<uint8_t> gapped=t; // one deletion and one insertion: same length, gapped optimum
        gapped.erase(gapped.begin()+12);gapped.insert(gapped.begin()+30,(uint8_t)((t[30]+1)&3));
        queries.push_back(gapped);
        for(const auto &q:queries) {
            ba::aln_meth_candidate_t c{0,0,hyp,0,len};ba::aln_meth_alignment_t a;std::vector<uint8_t> window;
            REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,c,q.data(),len,0,0,&a,-1,&window)==ba::aln_meth_eval_status::ok);
            std::vector<uint8_t> fetched;ba::aln_meth_fetch_window(ref.ref,mo,0,len,0,fetched);
            CHECK(window==fetched);
            const int certificate=m==5?bwa_global_cert_band(mat,5,1,5,1,len,q.data(),len,fetched.data()):-1;
            const int expected_band=certificate<0?len:std::min(len,std::max(3,certificate));
            CHECK(a.band==expected_band);
            int ungapped=0;for(int i=0;i<len;++i)ungapped+=mat[fetched[i]*m+q[i]];
            int n=0;uint32_t *raw=nullptr;
            const int exact=ksw_global2_scalar_ref(len,q.data(),len,fetched.data(),m,mat,5,1,5,1,len,&n,&raw);
            const std::vector<uint32_t> expected(raw,raw+n);free(raw);
            CHECK(a.reward==exact);CHECK(a.raw_cigar==expected);
            CHECK(a.reward==cigar_score(q,fetched,mat,m,a.raw_cigar));
            // The displayed record: stock display normalization of the oracle's CIGAR (a terminal
            // insertion becomes a soft clip; a terminal deletion is dropped and moves that bound).
            std::vector<uint32_t> shown=expected;int64_t rb=0,re=len;
            if((shown.back()&15)==1) shown.back()=(shown.back()&~15u)|4;
            if((shown.front()&15)==1) shown.front()=(shown.front()&~15u)|4;
            if((shown.back()&15)==2) { re-=shown.back()>>4;shown.pop_back(); }
            if(!shown.empty()&&(shown.front()&15)==2) { rb+=shown.front()>>4;shown.erase(shown.begin()); }
            CHECK(a.cigar==shown);CHECK(a.rb==rb);CHECK(a.re==re);
            if(ungapped>len-13) { // certified: one match over the unchanged candidate window
                ++n_fast;const std::vector<uint32_t> whole{(uint32_t)len<<4};
                CHECK(a.raw_cigar==whole);CHECK(a.cigar==whole);CHECK(a.rb==0);CHECK(a.re==len);
            }
            else ++n_dp;
            if(expected.size()>1) ++n_gapped;
        }
    }
    CHECK(n_fast>0);CHECK(n_dp>0);CHECK(n_gapped>0);
}

TEST_CASE("aln_realign: adjacent ungapped bounds retain the scalar optimum and band") {
    const auto dna=[](const std::string &text) {
        std::vector<uint8_t> bases;
        for(char base:text) bases.push_back(std::string("ACGT").find(base));
        return bases;
    };
    const auto target=dna("GGCGGTAGTTGGTCATCCTCGTTATGTTATTGGCTACCTG");
    const int len=(int)target.size(),bound=len-13;
    ba::aln_meth_opt_t mo;mo.m.meth_scoring=MEM_METH_SCORING_NEUTRAL;ba::aln_meth_opt_finish(&mo);
    Ref ref(target);
    std::vector<std::vector<uint8_t>> queries;
    // Three strict mismatches cost 12 reward; each neutral conversion costs one more.
    for(int conversions=0;conversions<=3;++conversions) {
        auto query=target;
        for(int i=0;i<3;++i) query[i]=(query[i]+1)&3;
        int remaining=conversions;
        for(int i=3;i<len&&remaining;++i) if(target[i]==1) { query[i]=3;--remaining; }
        REQUIRE(remaining==0);
        queries.push_back(query);
    }
    // One insertion and deletion beat the diagonal by one at bound-1.
    queries.push_back(dna("GGCGGTAGTTGGTCAATCCTCTTATGTTATTGGCTACCTG"));
    int counts[4]={0,0,0,0};
    for(size_t index=0;index<queries.size();++index) {
        const auto &query=queries[index];
        int ungapped=0;
        for(int i=0;i<len;++i) ungapped+=mo.mat_ot[target[i]*5+query[i]];
        REQUIRE(ungapped>=bound-2);REQUIRE(ungapped<=bound+1);++counts[ungapped-(bound-2)];
        int n=0;uint32_t *raw=nullptr;
        const int exact=ksw_global2_scalar_ref(len,query.data(),len,target.data(),5,mo.mat_ot,5,1,5,1,len,&n,&raw);
        REQUIRE(n>0);REQUIRE(raw!=nullptr);
        const std::vector<uint32_t> expected(raw,raw+n);free(raw);
        ba::aln_meth_alignment_t alignment;std::vector<uint8_t> window;
        REQUIRE(ba::aln_meth_realign_window(ref.ref,mo,{0,0,1,0,len},query.data(),len,0,0,&alignment,-1,&window)==ba::aln_meth_eval_status::ok);
        CHECK(window==target);CHECK(alignment.reward==exact);CHECK(alignment.raw_cigar==expected);
        CHECK(alignment.reward==cigar_score(query,target,mo.mat_ot,5,alignment.raw_cigar));
        const int certificate=bwa_global_cert_band(mo.mat_ot,5,1,5,1,len,query.data(),len,target.data());
        CHECK(alignment.band==(certificate<0?len:std::min(len,std::max(3,certificate))));
        auto shown=expected;int64_t rb=0,re=len;
        if((shown.back()&15)==1) shown.back()=(shown.back()&~15u)|4;
        if((shown.front()&15)==1) shown.front()=(shown.front()&~15u)|4;
        if((shown.back()&15)==2) { re-=shown.back()>>4;shown.pop_back(); }
        if(!shown.empty()&&(shown.front()&15)==2) { rb+=shown.front()>>4;shown.erase(shown.begin()); }
        CHECK(alignment.cigar==shown);CHECK(alignment.rb==rb);CHECK(alignment.re==re);
        if(index==queries.size()-1) {
            CHECK(ungapped==bound-1);CHECK(exact==bound);
            CHECK(expected==std::vector<uint32_t>{14u<<4,1u<<4|1,6u<<4,1u<<4|2,19u<<4});
        }
    }
    for(int count:counts) CHECK(count>0);
}

// The equal-span scorer against the base-by-base path it replaces: the fetched window's
// ungapped reward (ungapped_is_optimal's sum) and the search's accounting of [len M]
// (account_alignment: a mismatch is an N or a negative cell, a conversion a non-negative
// off-diagonal cell). Random windows, every scoring mode, both hypotheses, read Ns, reference
// .amb runs, unaligned starts, lengths across word boundaries.
TEST_CASE("aln_realign: the equal-span bit-parallel scorer equals the base-by-base scorer") {
    uint64_t rng = 12345;
    auto next = [&]() { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; };
    const int L = 1000;
    std::vector<uint8_t> bases(L);
    for (auto &b : bases) b = (uint8_t)(next() & 3);
    Ref ref(bases);
    std::vector<bntamb1_t> ambs = {{100, 3, 'N'}, {300, 40, 'N'}, {700, 1, 'N'}, {995, 5, 'N'}};
    ref.bns.n_holes = (int)ambs.size(); ref.bns.ambs = ambs.data();
    for (int mode : {MEM_METH_SCORING_COLLAPSED, MEM_METH_SCORING_GENOMIC, MEM_METH_SCORING_NEUTRAL}) {
        ba::aln_meth_opt_t mo; mo.m.meth_scoring = mode; ba::aln_meth_opt_finish(&mo);
        ba::aln_meth_fast_t f; ba::aln_meth_fast_init(mo, &f);
        REQUIRE(f.ok);
        CHECK(f.collapsed == (mode == MEM_METH_SCORING_COLLAPSED));
        for (int iter = 0; iter < 4000; ++iter) {
            const int len = 1 + (int)(next() % 140);
            const int64_t rb = (int64_t)(next() % (uint64_t)(L - len + 1));
            const int hyp = (int)(next() & 1);
            std::vector<uint8_t> q(len);
            for (int k = 0; k < len; ++k) { // mostly the reference, with conversions, mismatches and Ns
                const uint64_t r = next() % 16;
                const int b = bases[rb + k];
                q[k] = r < 9 ? b : r < 13 ? (hyp ? (b == 1 ? 3 : b) : (b == 2 ? 0 : b)) : r < 15 ? (uint8_t)(next() & 3) : 4;
            }
            std::vector<uint8_t> win;
            ba::aln_meth_fetch_window(ref.ref, mo, rb, len, 0, win);
            const int8_t *mat = hyp ? mo.mat_ot : mo.mat_ob;
            int sum = 0, n_mm = 0, n_conv = 0;
            for (int k = 0; k < len; ++k) {
                sum += mat[win[k] * 5 + q[k]];
                if (q[k] > 3 || mat[win[k] * 5 + q[k]] < 0) ++n_mm;
                else if (q[k] != meth_code_base(win[k])) ++n_conv;
            }
            ba::aln_meth_read_bits_t rd; ba::aln_meth_read_bits(q.data(), len, &rd);
            ba::aln_meth_ungapped_t u; ba::aln_meth_score_ungapped(ref.ref, f, hyp, rb, rd, &u);
            CHECK(u.reward == sum); CHECK(u.n_mm == n_mm); CHECK(u.n_conv == n_conv);
            // and the optimality bound gives the CIGAR the DP path returns
            if (u.reward > f.best_cell * (len - 1) - 12) {
                ba::aln_meth_candidate_t c{0, 0, hyp, rb, rb + len}; ba::aln_meth_alignment_t a;
                REQUIRE(ba::aln_meth_realign_window(ref.ref, mo, c, q.data(), len, 0, 0, &a) == ba::aln_meth_eval_status::ok);
                CHECK(a.reward == u.reward);
                CHECK(a.raw_cigar == std::vector<uint32_t>(1, (uint32_t)len << 4));
                CHECK(a.cigar == a.raw_cigar); CHECK(a.rb == rb); CHECK(a.re == rb + len);
            }
        }
    }
    // --meth-context cpg keeps the base-by-base path
    ba::aln_meth_opt_t mo; mo.m.meth_context = METH_CTX_CPG; ba::aln_meth_opt_finish(&mo);
    ba::aln_meth_fast_t f; ba::aln_meth_fast_init(mo, &f);
    CHECK(!f.ok);
}

TEST_CASE("aln_realign: the hole bins give the ambiguity bits the run search gives") {
    // A reference over several bins, with runs inside one bin, ending just before a bin edge, over whole bins
    // and at the reference end; bins and windows are checked against the reference without bins.
    const int64_t B = 1LL << ba::ALN_METH_HOLE_SHIFT;
    const int64_t L = 5 * B + 777;
    std::vector<uint8_t> bases((size_t)L, 0);
    Ref with(bases), without(bases);
    std::vector<bntamb1_t> ambs = {{B / 2, 7, 'N'}, {2 * B - 12, 9, 'N'}, {3 * B + 10, (int32_t)(B + 20), 'N'},
                                   {L - 4, 4, 'N'}};
    for (Ref *r : {&with, &without}) { r->bns.n_holes = (int)ambs.size(); r->bns.ambs = ambs.data(); }
    ba::aln_meth_ref_index_holes(&with.ref);
    REQUIRE(!with.ref.hole_bins.empty());
    CHECK(without.ref.hole_bins.empty());
    // bins 0, 1, 3, 4 and 5 hold a run, bin 2 does not
    for (int64_t b = 0; b <= 5; ++b) CHECK((with.ref.hole_bins[0] >> b & 1) == (b == 2 ? 0u : 1u));
    uint64_t rng = 99;
    auto next = [&]() { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; };
    std::vector<int64_t> starts;
    for (const auto &a : ambs) for (int64_t d = -160; d <= 160; d += 7) starts.push_back(a.offset + d);
    for (int64_t b = 1; b <= 5; ++b) for (int64_t d = -160; d <= 40; d += 9) starts.push_back(b * B + d);
    for (int k = 0; k < 2000; ++k) starts.push_back((int64_t)(next() % (uint64_t)L));
    for (int64_t rb : starts) {
        if (rb < 0 || rb >= L) continue;
        const int len = (int)std::min<int64_t>(1 + (int64_t)(next() % 300), L - rb);
        std::vector<uint64_t> a, b;
        ba::aln_meth_amb_bits(with.ref, rb, len, &a);
        ba::aln_meth_amb_bits(without.ref, rb, len, &b);
        CHECK(a == b);
    }
    // a run before the reference start (malformed): no bins, so every window searches the runs
    std::vector<bntamb1_t> bad = {{-5, 20, 'N'}, {3 * B + 10, 9, 'N'}};
    Ref neg(bases), neg_without(bases);
    for (Ref *r : {&neg, &neg_without}) { r->bns.n_holes = (int)bad.size(); r->bns.ambs = bad.data(); }
    ba::aln_meth_ref_index_holes(&neg.ref);
    CHECK(neg.ref.hole_bins.empty());
    for (int64_t rb : {(int64_t)0, (int64_t)10, 3 * B}) {
        std::vector<uint64_t> a, b;
        ba::aln_meth_amb_bits(neg.ref, rb, 64, &a);
        ba::aln_meth_amb_bits(neg_without.ref, rb, 64, &b);
        CHECK(a == b);
    }
    // no runs: no bins, and nothing to find
    Ref clear(bases);
    ba::aln_meth_ref_index_holes(&clear.ref);
    CHECK(clear.ref.hole_bins.empty());
}

TEST_CASE("aln_realign: hole bins cross a bitmap word without reference storage") {
    // These functions read only l_pac and the sorted ambiguity runs: no PAC, contigs or index.
    const int64_t B = 1LL << ba::ALN_METH_HOLE_SHIFT;
    // Hand-specified half-open ambiguity ranges within each short window, independent of the run
    // iterator and the bin builder.
    struct Window { int64_t rb; int len, amb_begin, amb_end; };
    // Builds the bins for runs over a reference of l_pac bases, checks the two bitmap words, then
    // checks every window with the bins (indexed) and without them (scalar: the runs are searched).
    auto check = [&](std::vector<bntamb1_t> ambs, int64_t l_pac, uint64_t word0, uint64_t word1,
                     const std::vector<Window> &windows) {
        bntseq_t bns = {};
        bns.l_pac = l_pac; bns.n_holes = (int)ambs.size(); bns.ambs = ambs.data();
        ba::aln_meth_ref_t with, without; // without: bins never built
        with.bns = without.bns = &bns;
        ba::aln_meth_ref_index_holes(&with);
        REQUIRE(with.hole_bins.size() == 2);
        CHECK(with.hole_bins[0] == word0);
        CHECK(with.hole_bins[1] == word1);
        for (const auto &w : windows) {
            CAPTURE(w.rb); CAPTURE(w.len);
            std::vector<uint64_t> expected(((size_t)w.len + 31) / 32, 0);
            for (int p = w.amb_begin; p < w.amb_end; ++p)
                expected[p / 32] |= 1ULL << (62 - 2 * (p % 32));
            std::vector<uint64_t> indexed, scalar;
            ba::aln_meth_amb_bits(with, w.rb, w.len, &indexed);
            ba::aln_meth_amb_bits(without, w.rb, w.len, &scalar);
            CHECK(indexed == expected);
            CHECK(scalar == expected);
        }
    };
    SUBCASE("a run straddling the 63/64 word edge, and one in bin 65") {
        // bin 63 (bin 62 clear); bins 64 and 65 (bin 66 clear). Includes clipped runs.
        check({{64 * B - 5, 12, 'N'}, {65 * B + 17, 40, 'N'}}, 67 * B, 1ULL << 63, 3ULL, {
            {62 * B + 13, 97, 0, 0}, {63 * B - 32, 64, 0, 0}, {63 * B, 65, 0, 0},
            {64 * B - 40, 96, 35, 47}, {64 * B - 6, 1, 0, 0}, {64 * B - 5, 1, 0, 1},
            {64 * B - 5, 12, 0, 12}, {64 * B - 1, 2, 0, 2}, {64 * B, 64, 0, 7},
            {64 * B + 6, 2, 0, 1}, {64 * B + 7, 65, 0, 0},
            {65 * B - 20, 96, 37, 77}, {65 * B + 17, 40, 0, 40},
            {65 * B + 57, 33, 0, 0}, {66 * B, 97, 0, 0}
        });
    }
    SUBCASE("a run in the first bin of the second word, after a clear bin 63") {
        // Windows that start in the clear bin 63 and reach the run in bin 64: a scan of only a
        // window's first bin, or one that stops before its last, misses the run.
        check({{64 * B, 12, 'N'}}, 66 * B, 0ULL, 1ULL, {
            {64 * B - 40, 96, 40, 52}, {64 * B - 1, 2, 1, 2}, {64 * B - 64, 64, 0, 0},
            {64 * B + 11, 3, 0, 1}, {64 * B + 12, 40, 0, 0}
        });
    }
}

TEST_SUITE_END;
