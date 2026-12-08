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

// Bundle size test payload: 4096 characters
export const BUNDLE_SIZE_TEST_PAYLOAD = 'b017989d96073914080faf22cb0a1a39f299fe966b51f88746bd07bb6e24b1931a66bc03712bb255ac4a493ed99fa168855577519174a4f018403f68d838e4077c13c0aae537184da9ad411deda67a679c94f640984ada7f8d5c15f18c102c0f3ca43ea4193fdcb92640ca718bc88edbc68d457dcb181a1da8f435106fb82453f62211fab0c3bce5339e88fdab3c0311ecf3264da47756b7d1f742a03ee025ca6ff0b60c248ea929f46e3391986985208aa711119e980cbad4a64f501ab77545fac2f9e3ca08b1750adb5b198ce24b1c1a9591f848ec3e2f0356379b46b4b455ec8a872b316bcbfab23b8980b1e988aa96be0f83ab2cbe0459f9a13decaa55e9a60144d3f104cf0bb5d727432d3db31225973e1afd1742ee86fe2560c601535872c260589d3fa3a762344121df94bae5a24421152ecb88ed84c709f73bb682e37eda380cf3f1e33692a879b89680777ff87489c13b4733f4ff02457cbaf64d777a42b6da71f43dd046e72b805ace8aed4cc5aca6d4760ac91de900c4aea3752f14c32f039c24a4d80041fdd441d7c802296bb2c89d46212164131cb44a2589a83ef1ed81361c8bbb85ccae887e43c143b4f3bdd2389edbfe15dbb99eb2a73c90f707cf4fde79578e04f99c8597a5b6fbf174e598d918fc11da3ac2c9c2f07e50f09b08b699e9c49ecd0147f28f34f9c23839cc24cb4a1b9f48cc64407e520a6bae186dfc7cad72e6a9ccb6258c8c2ce31a355c732a005d767573c8081b8c6b89f44e8ee2ad47cd244076d6d4a6acba634a2d42b211cd96a2fe48696809e8367900ff96551f4f56f0ec3e5a798ddcb74bd47b3c40620bc6c802b4fce00487310f5b3981aff1a7125e3e00c4d849f4990d90d3b6e561fc51a964c4d193822457e6e2833ade6711a47b1153905c8171a5f8a91b35bbaa038ddab04226595411bf74301a937c56d60243c09d1414feb3f373ef7fda5546c447ff6f4e9f3a37880512d780bb9bb0d583b1ef73b9d7d2c0de587623b731e000fc65571b8cb676d4b05646a3b2bd04070f82e314b7312ddcdad2822e2fdaa4bfeb3daacacefab41d37af99ff526d4b11e88807e59e268a4d4452e1fcb5dbc04bec6cc97e7f49e2fd957994545602706ecfd435532bcac8d61da32e4f24ac95b38e92585d8ba58e0ec3386dceb0848f9465acff6586d5951f03b934a0099615322b39bb67bc241af408da2ae24a77b6c3ef89db7f007915c85abfa7018bf722ba3205be64aa8a42c4cc9460cd69e4509014947a3494260ac6dccc8cf3ab75ab3f12f948e9577c2ab7d058d4e93fda6132c07cb6cc25280b35d17d64e3612a452e429bbd17471ee664718c2801e2cd539e307411095c5471a3fbae1450a797dd6d3209cd8994e06666d5c5178c09792e45a9619a248767d915bc8e54bacc0af3aafd9ce9824cb54ff0102697c16a5e1adb965e1657a5b1901793307257d95a816af891e6cdacfee7530f88f51d66e1dbab6fd149cec199251e9640d5edc4a33af4d4542847b57a666ca4264848928d93da8534a7db96134ffe21c97f926a8637e3fab07432f93d1675cdd4818efe3e42ee203d1b2361b26c86199ccda12d627b5f8a732a483335c6962b20fa9ba341ffa3610e305c76f716c7612e07d295a85ab4526b1575164e2a40194b15b0908a1fb125b0f036d6a188622f2561c245ca95612de02e58d1002dcc76666985d22ebfd509a687f3d1bf870daf953f2c889dec1e45442e4ca39a94a03eb11b7787f5e2e3db04a5118743b71817010ff9279ee3f357669bc976e320f0a155940b72ac846bc2c059803819e5e3999ee55fea240b2b064f2bb4d7d3ec11bd6fa67ddc1c1892441a992c94096d3676b0d280aa23e18fc445f3936626c50758ad50d570ecd39c277bd73fae44b5e478a3380e126053673241b388ba2d9f0cbbdb3d4392fb98476ae2ea2f1bc6ae7e33bb7251395b3de19496ea2609405f577c6302d658e355072cf4514c00389fd5c4a606490190ae6f47d783cc0b489142cfc339402508b726029136e1e692e88ede580ee676971eb935de74094c2f1d82b6df3c522ea82b469d3e1cc8086ec94de482d20b2373b50b8c75b60919f4bc60e2d67ad52d449b57a48467a4482e3a192fa0d42638f30edff23f87c01cae176acf16ec67bda8073ee67bbc9bcdc8cbc0763660874a2cad4560cbd216435c2db280ae3f0d4fa873395e047a51f839239006941899d5f0836cecc38c696e07179be8bf56178243aa2c87601d9f5c451534722e767a3859269e9eafafbfdcf9c096e70af99c0cecd914fdf2ee9654d7a2a40e19d31542acfea61fc83f3966bd73705f0f2077d30be0e6bd2334d752a46a38adad9a2702337dfde286222a3c599fb682ac18103fbf02b848d5ea70e302d95de7237e74229170cc8997cb59eb41cec370ec688acca8b02d3f18d42d08dfabbbc01b76d6eb27af80eac124b13fb42ee14a9bbd12ff6ad5f1638e7cbefe6f3e76226bd466ecba77d202a47e63c39284e55aebf775b94c6cd1645648361b392eaf991c6f4d5b047f76f9b827979cbcb0ceef60f1f6d1e0fa8104fbb7e78310c611b6b766718230391b55311f46cdbf5822e25a5dbd916715d9a3ccfd73a280ddf90bec3acac6533da5796449c2a856ba5d3c6a7f424774e248e01b9a3d6e8a249a484bef82b63fa9e2101a5b661db9baef34a5e233b58785eb7c530a522486d638103fc8c4854d9b57ca1646815837a7ef2b8ea512f1aedbad9c7c2f6c62198807b25e83f18fea620d3fbb232e20cfcd82cbb99a6d3b6619114280d76266f93d30da380365f4b5409c7e35eff1c081abf267ffd7612787f295da36b26fe5c900e99eefaa0f8ef01985439dfcc293beadbe63a8';
(globalThis as any).__bundleSizeTestPayloadLength = BUNDLE_SIZE_TEST_PAYLOAD.length;
