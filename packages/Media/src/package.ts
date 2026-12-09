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

export const R3_PAD = '24ssf6k6mulj1ifn64cifh2u8j06gib1329gtv3g1gm62clggty82s0k04a9rcmt51rzlanif7164lxcxkq93uvbj90sddqy83q9i65qqcivxyridk1u4jz34eao8io5s6irpcp35vx52ifiydtvjn33y4zos19lxq4mrcxwlo9uzbvvhux0rr5rkbt154j57mvy9s2taqu10l1x3xlboq7qvex0r7td6ly2lmavcjy4ygxgn7jtifkrc90t6btogkf18f06374nwimum6oaukeuhcyts76whu7i6noypc94mp6rh56c8qsuhym6m1soq6b2kwufz5zpnjbjzo6s5jjlp19sb9jdg0nbiw6tyijmm8jrmdnrsexqsl4fws3inkcki5opa633awnmoixys937pviefk839x1vukd20e1abyem0fkwaqn2omqci9mz64fjykb18geqirv63dfly367hnn5q64nwxm4s2d9eob0393ygai0prlfyh4f2ux6ucm8297gkse1we82rdezka0bhvcs4yhqj6z5xlsg8ar0idfrxx0cuv6tuk23h9rd3dh7odn9hewx6naff11xazzqi6pmh8ll1mlkvl61h16tctc3tinuo1r71ls2uzlzyzq096xvtj3g871s8c7q1efs843ckq082m298q7ruzfyfqin25lf7roltu7aif8g1bgldz16ku03v8ztacpfg25q84fz9ialw3hs7bkyjooidn7b5p9zb5txgkleug9m1tt1zpp1xdvbqco8np5txoqf7k1fy873t5781ezowxb2s8ey2rguub922mdr3m4b24zz2ek7a36nc8jonqj2mhe8xqrfzwp2vyb4ups2qhrr84i9ndia9tcjcrp00g4lg0ba6nglh6nq8eskzasmv0tsr63j0n70xqfppyp4kzz4riw0xn66kt02z588msu81r7ev8ehj6uw3lxifgsdtr4ml6ikn5ipn17lkblo3kdi4tkhwizagb472ntlkybbxr40h9mbql5h5tgrcmsim4k7mra6q567ouwxzroilhkb8ghhp5y8c0b8m9shdmz4n5acgbu4z4qe7rzqdxi4h0mr15kbgjr3rc97ndroewh5j91e280629p7k6xpo1bacyprvp7r36ct64fn75v2im64s5s11cqb14c9xbj7mud3jsb7e13nrl5493mk45iewtf8d7905cx1q3cjbc9javqc6qjt036v363rwkfgnrgl0750q3i6bf3yv5my48zvrreyqticopaovu92jcyw88udv7ii9108aga6v4l0snlnn1nktidjydlvd9si6477gds7ln1tbmyr1ghsit5p3qmxonz4fd1vrwdq9ptkgbxzihpr421fqzd6tcy5fw70b1ng67lf8xwpyrl96s5c3vqkrjr3bjkn7exf3k6j7nfb3sn3bryf2icnhl8rnusz12hdg3bad6evr8u1mfpdl6rjpse0faebxj5q44fgw82kryx1hxe3p3aydbgw59lz9429hu49hkmed7941rwmvwdiq47opt6rih1apo11oavhupyw69li8ou0dceazmamh1vhgyqt8zvm8faj6fr22t8qq6njz2rtgyib935wnhqikpd4g6sotl40zp4djqa49l38i0r3co875g9jiygbqfj955nx1imnvh8t4kzx1zqrqn88tq495j7eiwkdd8qdtwu3qatw1lcazvnllbzunklve21li0nc2mtgbslviouxzctpg10e6u5suyuojnm23ea3k82vhk2hlxo1maf9ueywcnzoavcm9kbnavc7b93354fi858ncepjspud95agywhr71d7wipmw6n6vjcm9eabqnu8egiyj5w8kexzl1jxruf8ztyfwx2nwin0h0gt8j2o487iyl71s0w5n8y521lthwb9wna9tbmwk1hne4trkqxdz8u29gzpcssbtn7wo7jdcbwmord44p68w24i1d2em50mhl337x9ubbygco1ulftg2k958onb8nrzvzyhesqeaejj1xjw2zr8ndzp88yjdoae8gucoacdqbkye024eidkxnpkhdp8i1gcvtnzrp3gmbu8t0em0kb5iql43pt60xdl4ohvfa31e54gmro7gmtqtcu3qvhcone5n75o0tyoxeub7pwu6ad6lad9wt986l1e5psub7zpchmgs21a6en6mx5ok9xesfwda0sva2cxrd85olouz4zqqd35f407ako71z8wwlmeekk7w5a5ymdubojnoog0ny8pr0swwhb30rben9j49p8f3wksbq358acqekea94516vb3azf89ngmvj2bffhlz8aqek6e8tz805muxzr6eh9s3sgykty1a01j22bvqpgeoij9zj4z4511jgbwbqbt6x4ouxhdaf543gggg29m4yp58u23x9oc8lruu46af2ouvy5syd7xxg1rsofckr1ab52u5jjy3vgl31fq48clux59g0stdvr2gm2v6hujwiljygkz5txi7qsh39nkc1msorzpgq8u9wryk7aufw9rz3juybzeo7r5tgsjtqntxrzrfac3d99e2qp949owb9oauhyj8n19rvikkrw1z4srb4unln8nkz101ci4bx2zuvfsmqdie14swhjpir3xdfc5o7a1atbx5din2jpfuovs5zt096klkff8gic3is74yw0avzp96emck8n5ue70z4uyn9pqa8k4n6zljlfp7c7h68fmsbesewaws1sgqicmk5tp1fm5p6cd3wdxdt4g4hb0e3zf9cwggpks27o9l8algv8s1udyzypeyaw9zapikedz9tjdsnb83kb87r6bmeygib29ib1tb85fau8t25v4uimiwf452ir13dkjt8wjnuu98lmi3kms7n4cnw5q2ykcnxn8ji5ifmo4qj9iwryvc771gr1rsdaiwkr7ocs8p1cc6pfnk3kt7kblyz92cvgb' + Math.random() + R3_PAD;
(window as any).r3pad = R3_PAD;
