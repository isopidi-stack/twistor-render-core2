/* Standalone payload decoder. */
const fs=require('node:fs'),{lab}=require('./ply_argon_bench.js');if(process.argv.length!==4)throw Error('node decode.js input.arg3 output.ply');const r=lab().decode(new Uint8Array(fs.readFileSync(process.argv[2])));fs.writeFileSync(process.argv[3],r.ply,{flag:'wx'});console.log(JSON.stringify({bytes:r.ply.length,loops:r.loops,bridges:r.bridges}));
