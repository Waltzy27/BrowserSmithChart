// Packages the single-file offline build (dist-offline/index.html) for download:
//   release/BrowserSmithChart-<ver>-offline.html            the app, one file (any OS)
//   release/BrowserSmithChart-<ver>-windows-offline.zip     app + .bat launcher + README
//   release/BrowserSmithChart-<ver>-macos-offline.zip       app + .command launcher + README
//   release/BrowserSmithChart-<ver>-linux-offline.zip       app + icon + menu launcher + README
//   release/BrowserSmithChart-<ver>-linux-offline.tar.gz    (same, keeps permissions)
import { readFileSync, writeFileSync, mkdirSync, rmSync, copyFileSync, chmodSync, existsSync } from 'node:fs';
import { execSync } from 'node:child_process';
import { join, resolve } from 'node:path';

const root = resolve(import.meta.dirname, '..');
const { version } = JSON.parse(readFileSync(join(root, 'package.json'), 'utf8'));
const html = join(root, 'dist-offline', 'index.html');
if (!existsSync(html)) throw new Error('Run `vite build --mode offline` first');
const out = join(root, 'release');
rmSync(out, { recursive: true, force: true });
mkdirSync(out, { recursive: true });
copyFileSync(html, join(out, `BrowserSmithChart-${version}-offline.html`));

/** One folder per OS: the app, its launchers (executable) and a README with the version filled in. */
const packages = {
  windows: { files: ['Open Smith Chart.bat'], tar: false },
  macos: { files: ['Open Smith Chart.command'], tar: false },
  linux: { files: ['install-launcher.sh', 'uninstall-launcher.sh'], tar: true, icon: true },
};
for (const [os, cfg] of Object.entries(packages)) {
  const name = `BrowserSmithChart-${version}-${os}-offline`;
  const dir = join(out, name);
  mkdirSync(dir, { recursive: true });
  copyFileSync(html, join(dir, 'BrowserSmithChart.html'));
  if (cfg.icon) copyFileSync(join(root, 'public', 'icons', 'icon-512.png'), join(dir, 'smith-chart.png'));
  for (const f of cfg.files) {
    copyFileSync(join(root, 'packaging', os, f), join(dir, f));
    chmodSync(join(dir, f), 0o755);
  }
  writeFileSync(join(dir, 'README.txt'), readFileSync(join(root, 'packaging', os, 'README.txt'), 'utf8').replaceAll('__VERSION__', `v${version}`));
  // zip keeps the Unix execute bit, so the .command and .sh launchers stay runnable after unzip.
  execSync(`zip -qr -X "${name}.zip" "${name}"`, { cwd: out, stdio: 'inherit' });
  if (cfg.tar) execSync(`tar -czf "${name}.tar.gz" "${name}"`, { cwd: out, stdio: 'inherit' });
  console.log(`packaged ${name}`);
}
