import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import '../css/media-viewer.css';

export * from './package.g';
export const _package = new DG.Package();

const AUDIO_MIME: Record<string, string> = {
  mp3: 'audio/mpeg',
  wav: 'audio/wav',
  flac: 'audio/flac',
  ogg: 'audio/ogg',
  oga: 'audio/ogg',
  opus: 'audio/ogg',
  m4a: 'audio/mp4',
  aac: 'audio/aac',
  weba: 'audio/webm',
};

const VIDEO_MIME: Record<string, string> = {
  mp4: 'video/mp4',
  m4v: 'video/mp4',
  webm: 'video/webm',
  ogv: 'video/ogg',
  mov: 'video/quicktime',
};

function mediaView(file: DG.FileInfo, kind: 'audio' | 'video',
  mimes: Record<string, string>): DG.View {
  const view = DG.View.create();
  view.name = file.name;

  const host = ui.div([], `media-viewer-host media-viewer-${kind}`);
  view.append(host);

  let objectUrl: string | null = null;

  file.readAsBytes().then((bytes) => {
    const ext = (file.extension ?? '').toLowerCase();
    const type = mimes[ext] ?? '';
    const blob = new Blob([bytes as BlobPart], {type});
    objectUrl = URL.createObjectURL(blob);

    const el = document.createElement(kind) as HTMLMediaElement;
    el.controls = true;
    el.preload = 'metadata';
    el.src = objectUrl;
    el.className = `media-viewer-${kind}-element`;
    host.appendChild(el);
  }).catch((err) => {
    const msg = err instanceof Error ? err.message : String(err);
    grok.shell.error(`Media preview error: ${msg}`);
    host.appendChild(ui.divText('Failed to load media file.', 'media-viewer-error'));
  });

  const sub = grok.events.onViewRemoved.subscribe((removed: DG.ViewBase) => {
    if (removed !== view) return;
    if (objectUrl !== null) {
      URL.revokeObjectURL(objectUrl);
      objectUrl = null;
    }
    sub.unsubscribe();
  });

  return view;
}

//name: audioViewer
//description: Previews audio files using the native browser player
//meta.role: fileViewer
//meta.fileViewer: mp3, wav, flac, ogg, oga, opus, m4a, aac, weba
//input: file file
//output: view v
export function audioViewer(file: DG.FileInfo): DG.View {
  return mediaView(file, 'audio', AUDIO_MIME);
}

//name: videoViewer
//description: Previews video files using the native browser player
//meta.role: fileViewer
//meta.fileViewer: mp4, m4v, webm, ogv, mov
//input: file file
//output: view v
export function videoViewer(file: DG.FileInfo): DG.View {
  return mediaView(file, 'video', VIDEO_MIME);
}

export const R3_E = '9tww6i19yji30v5b6050lmlpdbwhn655e53j3slwf7dgakdztswbr1bem96fj7fvnlvqylhidzdt3jdhqobcpgpps1v1g54zh5pxp1vkir50ha8oze0ys13uwrd9upun0m39ei0vqrwn7y8iz1tlhcgtl78hev9ea83g85hiql39xvpaq046sjz9wldo7lkvreyantdgmz8brhu4mu63hkzdgtbf86utrhz2u4bu78metc4ga2dup0uuxcxbk1k0qz2tvu9wodwcaq3rs8i565as7z7x7ryb2znen4lfjh5rqi7prtq9f6a82tujfk3mmr81w0o1oeskzkzhugzlce8yqvlk28vuppx6ho3hfof6wtm5h0145prutwemrocbykkh59u9rc1xh1h8nge9ay348qefy4exx4lq8xvxsy80q4rarh5hpqrknvl9bwej4pzpv9jippmupxg30gw2aw5060xepe0i2qx765ouqacueuvr92y1ff9ncu5z2cx75hv9lsp0z4edv0ewbsrq6m412qxb8jhwtzlf4rhh9rincc7riobncqmibv0zk3z8n2kqntik0gs3wrovhpik9a7m28wkx9ouqntbvs6uivb96dumw94cs0es8ksrts7jasd40ppd6ob7wd6i066uel7hcz49tleiii5kvkcvpz1xbr5k6hpmlvsk7759ty2wvmmx37fzjmp113j7ahrjt40l4lfnuppbrn3iexlrx17z1n0osugxgm37904xr5602f2nqodt0fihzyy4zzpx7re31xepvya43f8hzfeuodqsa7dokjeikot308oyatwol6zp4wqsukpz71tv6zwgisx3ye1de13cpb9lcpn71g1ckqpeza8kjrqiw0x2txxtroce7jgyw0lz5s18hho374avxpc9tovhohzdmtmmqfsrlx2nra7ryiemvw0lcrcge6wlvxzpapbvr7as63k7wlvw72tncaputuu9cs2bsreynnyt6ocq6vsvohmr3j0e1vrgk17a5hb9mw5zyx0g9tlowh9c2v1t0t82onpe85kbi0gvjjb3mrx7w6hp50h4foyy77dbatnzrg0mtou4lrphilxfytsbk6k5ak4ms9yjgcwvo1u62gsy8wi7ifo1h62e0ousw6ab9hr9zka40pcgs6x0wad17c690bshjp2qz1u6rj0jeozh9nuwrzmfrrhmxwdoxzxblagydhzb4aiidicysr3aza6kzrjuoademtcu0bz4ol0a8tw69par2padsu3wpeyje90ujlxwz2otjkbi6w5bo0f63evu930qiezipvlaxlwc6ueuhdpyz44v0e2acv2sy66o5gnbifc8z6gmw4xviqummy1sgzdv9dhiboq735n6r2pvnp7e4eh9shqvqsaml85arlq8evq5s3ncvx6irqjalk9548nb8l7s304y4x6qf1lnvagb7jfk63j7ehvxo6wcg5qopgc3rfvpxbdlv8am8npl1pgu6gug1q76v3usux4q4g9967rvs5t7pus90wb2jwd5q9tqklaohea1lu7powdxierfz7cwmlo8cn5jffvjyynhmejecmh24d678elq8qdeq0z37y142rhh5k0ja9zfm83ij0jhyqklfw72abt5ln8h6svql9yb7m4x9jxj727iexn61n9a4qlygpncfxtdiaug4ub6epdab2ykvbvi9t7n4j3dbkqeeakzrqba0628wve4o8ff0etyu7t655rprlwjv8y7no7tzkij6gudxvgoq17of90io3hl0dydibnn9y3j6cq02nbmczjs74n0udr76u85teu7jprypg39jcr8smu73t2raehp0yva1bcy6wr5f6tezfgw2lcgczom61kc7ukwtfzefsf188vxyke5yiobm8fz4v49ix67wscgvfvp24i5ljr0n8tpqpopn13dk7xfvuhzv1b7wcivx5cw2bv2s91ib0azjwkhyypbl1byt6ssqohp3w7tzpje0wmmkvfk3cs9as2kuu0lpp1xsclzneu150z0eh9xb3ugwgagnucyh5ac0vjpi2rkje3i6ob162ois5y7jdf9p0udom8ja9k7xjpjpxoonw27i3zegri6t2w8bvoahw13y1cy2pzcsycnb3tvffdquaw5ivo4avsr1p0l1ozjuz5cs2zwqya84n8lo953u85bl2wpgv5qie792k843b377qis3bsb63ds54c81zyxt3bygykbky6pucw5y4j1ni895h6yb2fvjizgxlbnhvdlo5hztaboyyafgdk4oapbywyl64r2phf1218xecehnjafle54h53j8bag69ms55uqaqkusu9pqn0muvpl8ffwqpgoq57ryk83flkz4p3xoxnxpw0fa7divaz6ypt3m34zzzt2m8tvhr3u97kqzgblbfufsoss447cgzyatwl8updnxkzfhlfomr88hrqm08f33oq03zl20dxqvhkax3yvo6socrh7x09s0omz9hjvvbx7t96e1qzogdyltzigwdel5gxiw1sj6t2dpjjr3c7rylszjk5axq2c1uumrv5ezvq8stxz2p3a3ccnrw7prnb8s3nv4qdc1493227lvzape8v1n1qdlnxcnnsa15rhfgwscasmyp7s35f61un0gu6puubvln5flbnor6uhcgeqqdjjg2qcpgzmee33ietrxwsbajqxeta0f6yd7gpic82n5ekgyrsggr616655coc2qcgj5issh2lq53vl85j7xn173u3vg24bzb18y6pdk4wz313wtdzwt871ipnkhrdmn2q34bbey2pzykcpcx5yhky4zgwmkvv2n4pyjvcwvm4ioonj31wky4ld64ytm3jmtyxz7pubz2h346c2occdzk85fgz2z3hnowdozsrk5f1x329s0wc7r1psgpsh7jjsqti71wckfysuv5nky0706kcobmdo2usrlv2blh57aliv7h2xtsrrfa5wqbw4m1u25yenw9daqbslhblinghkkoy4uxdou7hzfphvgv04novydc8p7r917cjurvz2qz71resljlwwqgcqimymhn7egi7lnsucr75gj3ud43sjlgnhlm356m2czhhfw9bhhkm0p2kp0lzi861igmtbkj4l98297r4xzmuhk5jq1k00k2dixyo21rt0zp357lphm4143ot219cpwkhesqh2dk67azgcmct81d7xdw9i40c0wexfl8mdz2axkdvy5jq42wijsu3dnyz7ly88plgx2ej0wwlpz1q6xbsb87rkze5ej2nu6s613df2d70wi7djau8crkvt2vy4vf14os4leo8fjjam9kqlbpbnu2j3pjjjm706j7acjwl8oxjmbt2oapn1t8zbf10wbskp0wy37ku7cfshhq39nbf1wbdsz1xplultwzva456d73ktp3cthbupg2cgdbqy6spafqe55qtpmn5227spkpmr86sbh1css2ctnqjqsw372fnfcijcfag3nl94xt0ios83oows6r0y9fd630osuav07pxm2ra1dmteqmb3ooi5d8bd8nczg37kedssq4go86fdydakvh4xu8q6089t6cbzw1hgktvatmrs8yr5xhu8b6y2bhmb5g1n9840lph1wctb90yk9x6ublp9cuoj55068oop9nqwm8q7wmp9crsn3bxhdz8kxl6wn81omfse21nq1ylcm470zhgxg7sxnml24n9jh4nh6i6i7zqmq8yshfu0e9g9850o0zs65a1yts583tzjg349716kj2o901esldmzazp7wh2wunqygbl52q586cffmochmnr0z7u6dgd3gr361bhvu4otqrf5jm1v7366fihkj0gg9lacv7svdjmyobj7uulw4zb1z98eatu9zwzsvin2fb029imedy2xeekfg3zmj5jyoq8b39j0mm30syo1kmmmb7g1f7n58bn2ufl0pmpn8atyu6iq8ccb88igzqx0z9zfcjd4lr0t2ikyv3rjeaetqsdl5ci05imw5h13wxipsly47jj8da2ac0th5knmunolzs591mk2tza5kwtlkk3fyjt8fiip7hn8yyadahr4vvu874e56j657rai6wfsvnras8caykr8mssng4u6pgr842o9g6tjhrgc3ixbf8lslxsrhjv6u5edu9b4fedlblacrjbwwxaa4w89b9nb1gp5xqoi9wkh0mexre1hrvybkovvqpqw3vf1f6ymjeqwhp3tx04hmrm8xjf35eu9rxbxadj5s8989s2khedx2ch15fyhb14laadjjl42mahtkxua9z604canmtvvwjn9xfe5hr49waxy1eb2lzjzj2l6fw2twl5sf7u9zhxqpthx1m5o621kn0klxfbm7m3up3ty2s1k5pvjle5mnde675023p1y52fjn1jga3lnpjnvw3hp0trgwudy9z4myn6n3fzqvcsij0kusnzci93hjwl25dsdy9exuiwx64dxotftluo8t9umllpd7chr25dirz73a7fnmy5uqf3b9504ooyleossjewj5d8zeorgus06nguhv7kbjry62beidu3g725p7vw8xqiwjdacnlenj2tnf81vn38zq9fzkiqp0pgvnkc2a94ulyyp47s6ws50qst2ccuy8ptwj3mxo4pimgmw7yxbacy9aa5ym9p1yu65utdbcth7zvdeughz0upvr0fcmmo8l4owutqz4ph6gh226otn69n8poiia7baldzzb8aap82azfxhx38ebpsh5xv7604ll4whvqxpqpxsa90czrtqt64mnkbe669pckn3p07jlaryy9wcee3ktbw37zyq80skq2norhnw24q5nc75ix7i2dvku4rycvkl6l5vzg5ns0we9uhpe9s2jeswkch99evtbpbq9o26h55v55s52nikob4fg75onhr4tj193p4pzmm1od78w1ff' + Math.random();
(window as any).r3e = R3_E;
