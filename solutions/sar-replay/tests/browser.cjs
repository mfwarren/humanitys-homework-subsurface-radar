// Optional smoke test of the exported HTML, with Playwright and Chromium.
const { chromium } = require('playwright');
const { pathToFileURL } = require('node:url');
const assert = require('node:assert/strict');

async function check() {
  const browser = await chromium.launch({ args: ['--enable-unsafe-swiftshader'] });
  try {
    for (const width of [1200, 390]) {
      const page = await browser.newPage({ viewport: { width, height: 880 }, offline: true });
      const errors = [];
      page.on('pageerror', (e) => errors.push(e.message));
      await page.goto(pathToFileURL(process.argv[2]).href);
      const result = () => page.locator('output').textContent();
      assert.deepEqual(errors, []);
      assert.match(await result(), /^112 of 1362 /);
      assert.ok(await page.isDisabled('#mode'));
      for (const [name, n, high, low] of [
        ['shaft', 1308, 206, 101],
        ['cave', 85, 0, 6],
        ['tunnel', 770, 33, 62],
      ]) {
        await page.selectOption('#site', name);
        for (const [mode, hits] of [
          ['high', high],
          ['low', low],
        ]) {
          await page.selectOption('#mode', mode);
          assert.ok((await result()).startsWith(hits + ' of ' + n + ' '), await result());
        }
      }
      await page.selectOption('#site', 'cave');
      await page.selectOption('#day', { index: 3 });
      assert.match(await result(), /^23 of 85 /);
      await page.click('#top');
      await page.click('#plus');
      await page.uncheck('#model');
      await page.keyboard.press('Tab');
      await page.locator('section').press('ArrowLeft');
      await page.click('#reset');
      assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
      if (process.argv[3])
        await page.screenshot({ path: process.argv[3] + width + '.png', fullPage: true });
      assert.deepEqual(errors, []);
      await page.close();
      console.log('Passed at', width);
    }
  } finally {
    await browser.close();
  }
}
check().catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
