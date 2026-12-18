const path = require('node:path');
const sharp = require('sharp');
const root = __dirname;
const names = ['mosquito_profile', 'membrane_cup_top_feeding'];
(async () => {
  for (const name of names) {
    for (const [width,suffix] of [[400,''],[800,'_2x']]) {
      const file = path.join(root, `${name}${suffix}.png`);
      await sharp(path.join(root,`${name}.svg`)).resize({width}).png().toFile(file);
      const meta = await sharp(file).metadata();
      const stats = await sharp(file).stats();
      if (!meta.hasAlpha || stats.channels[3].min !== 0) throw new Error('Missing transparent background');
      console.log(`${name}${suffix}: ${meta.width}x${meta.height}, transparent RGBA`);
    }
  }
})().catch(e => {console.error(e);process.exitCode=1;});
