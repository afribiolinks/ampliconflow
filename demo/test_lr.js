const AFE = require('./engine.js'); const fs=require('fs'), zlib=require('zlib');
const T=__dirname+'/../assets/test_data/';
const rd=(p)=>zlib.gunzipSync(fs.readFileSync(T+p)).toString();
(async()=>{
  const samples=['LR_SAMPLE_A','LR_SAMPLE_B','LR_MOCK02'].map(n=>({name:n,type:n.includes('MOCK')?'positive':'sample',r1:AFE.parseFastq(rd(`reads/longread_pacbio/${n}.fastq.gz`)),r2:[]}));
  const opts={platform:'pacbio',primerF:'AGAGTTTGATCATGGCTCAG',primerR:'GGTTACCTTGTTACGACTT',primerMismatch:2,maxEE:2,minLen:1200,maxLen:1700,minSize:8,alpha:2,lrMaxEERate:0.01,clusterId:0.99};
  const t0=Date.now(); const res=await AFE.run({samples,reference:rd('db/mock_16s_train.fa.gz')},opts,()=>{});
  console.log('ms',Date.now()-t0, JSON.stringify(res.track)); console.log('ASVs',res.asvs.length,'chimeras',res.chimeras);
  for(const a of res.asvs) console.log(a.id,a.seq.length,a.counts.join(','),a.lin[5],a.identity.toFixed(3));
})();
