// IO adapter only. All validation, statistics and report generation run in MoonBit.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
const limit = 1048576;
const root = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const built = path.join(root, '_build/js/release/build/cmd/protocol/protocol.js');
try {
  if (process.argv.length > 3) throw new Error('usage: node tools/synthesis.mjs [request.json]');
  const input = process.argv[2];
  if (input === '') throw new Error('request file path must not be empty');
  const descriptor = input === undefined ? 0 : fs.openSync(input, 'r');
  // A short pipe read must not retain an entire slab per returned byte.
  const bytes = Buffer.alloc(limit + 1);
  let total = 0;
  try {
    while (true) {
      const read = fs.readSync(descriptor, bytes, total, bytes.length - total, null);
      if (!read) break;
      total += read;
      if (total > limit) throw new Error('input exceeds 1048576 bytes');
    }
  } finally {
    if (input !== undefined) fs.closeSync(descriptor);
  }
  const text = new TextDecoder('utf-8', { fatal: true }).decode(bytes.subarray(0, total));
  if (!fs.existsSync(built)) throw new Error('run moon build --target js --release first');
  process.argv = [process.execPath, built, text];
  await import(pathToFileURL(built));
} catch (error) {
  process.stderr.write(`moonsynthesis: ${error.message}\n`);
  process.exitCode = 2;
}
