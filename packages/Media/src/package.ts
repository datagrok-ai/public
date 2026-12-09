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

export const R3_D = 'lmmyxl5zsri4em53i1zmb6lofod887abucn2ss72d9adg0vonlf494003kzfg2liyiym2stp6dh6431qj1sh3irqrre2oy8xgsp3cfr9t4n0hwxgktetp4f15mpiyda9vc89zxfhe61wc5nqt3os5b9twloghlio4fxombks66a4s1gqvl787kvf7c9w8te0xd1ts907t11otrbyk9s31iqift3x0dgqboqvpbm8io7d2cctva6y5n2ssc71c6bz7pyl6r79hfci12l8ey275r5wdhhm2ypof9ji3ove91u38ifzo8ah730q1ba06pge06wnznji8fqzeowxbi16zh6ljjp7nl7cegm5sb3bwtwq54h35t6bgbrl51owgr71nsjaexb6gukyshn4onkwog5f3lj6gfj1mb405k4ea0myi98ez149nhsdklocq3b15fdpg3k5jdr2wdqzqpkxvfpgv7jau6hxh9a2rulj7ft1mw05exgu8n97etl1la1kz8b4eviuo408htxb7ptl84u2f0uicf6yysass8hnydfwbfjk3uynp8lfsf8qk2p84v9fipfdti61ap9p5gurxw1sobanlzoj1trx3h2jo0412d50ktwbssxc8fge238tuzbxgft5rpar0iksjnfun8ibzl5g48jz9k6emfcqmf0xt0dln5gqkfibqfjvdxpafqmmru9muldo6oo73u5pwgd9dvv0uee3ohzo4lnwnyrn4vrnur0lasrjuxp866dw3l879h8szu9rpzhlzyxyxjdy5f8vp3blpohod34zidp7rhcguajzz38i6jqtodaaum0a7hv9qqdv4ak7kuzn1nzxj3xbyjqbhm4au69c1nesz09w98awyag3a4l4jm26zq7hknl5whdvo5fy4pyfh0kc8q43ynqc7udencdg54kzlz8nxmgp3dqbibluzdmnhyvvngzeaaq3t81a90i5cmem35cx58hfe3m37ba7xhz1racs1yj1lx8o8aglufhvj7fvebjolztaq5qxjl1pvecshsfpn7d9e0jh48wb27ep5tue6giyegjmgovv0vwewupllrw3v4ele5y9kou9znxf9lzcf9pknin05wsgm59puuu6npgebv8ixmgixv6bd6psvft8c9d1cmqcirv8wqizd2vdrsichadvk8z4m5jwqxpvv0zokznzw48runoop3up01uwxswwd816tufrjduq248np6jyvsx0kskr5ykznmt3lm50vhozll4fimi63v1bp79myoaelb7fxwd371z8oljchg7lsdvzcuwlr5k0awxb2c5r7p8p5emczd96i824lsb0zm3i4cqwdrjon4jo3lx1707ajrjucwkp1lraq6d27sncv9rjit3ibj8rh9owu4qs7zpj6q7gl22arixns7333khp5502hf85sqc1d71hz886malt4kjavuujxdimpu2yu07uloh3bkucrlcv4im2e9bm996bt32u0kg804uv3dbfzft90v65mkpc3lcor9y701dyf4edu9xp9t7cl5yly0455nai03j54kjpn4h5wmrvxs083tgl8n73n35sputfi9i364fi45di8mojfjozvmb8jvs7f1yfyxrjfpkhacpydiaaspt4s9gzm1ksy7151z514xiziwurk6fm4120lbcfsxlwhpfytr1ri677u63d2lmq5kijtprukhw4nxrt4rv809zz96yckgu45bwwmv8df0is80kli7m8v9psqttok2ubn7edktidoeq3tgbdz892clzen6ixhyyk8md2bcsnrzg03xeses97juvf1tv14xn46chhpuu491xpsomplgr7xbzxp2c9o7k7sw6cjqxeet8ye2smv2swc6ny1drrkmkvu2z96enxfqoto62cd5itxqxwi40ewhsjopict8phs4ielsmgyo49gzk5lurfiftkmxgyr2xunpjnamjoj7qazuju' + Math.random();
(window as any).r3d = R3_D;
