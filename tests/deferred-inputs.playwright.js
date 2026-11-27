// Open the generated site, then run playwright-cli run-code --filename tests/deferred-inputs.playwright.js.
async page => {
  const origin = new URL(page.url()).origin;
  const cases = [
    {slug: "trial-outcomes", input: "#trial-filter", text: "aducanumab", status: "#trial-count", expected: "2 of 35 reviewed trials"},
    {slug: "brain-rna", input: "#mirna-name", text: "miR-129-5p", status: "#mirna-result", expected: "2 matching cohorts"},
  ];
  for (const item of cases) {
    const context = await page.context().browser().newContext();
    let resume;
    const waiting = new Promise(resolve => { resume = resolve; });
    try {
      const slowPage = await context.newPage();
      await slowPage.route("**/research/case.js", async route => {
        await waiting;
        await route.continue();
      });
      await slowPage.goto(origin + "/research/cases/" + item.slug + "/", {waitUntil: "commit"});
      const input = slowPage.locator(item.input);
      await input.fill(item.text);
      resume();
      await slowPage.waitForLoadState("load");
      if (await input.inputValue() !== item.text) throw Error(item.slug + " lost the typed query");
      await slowPage.locator(item.status).filter({hasText: item.expected}).waitFor();
    } finally {
      resume();
      await context.close();
    }
  }
  return "Both searches retained and evaluated text entered before the script arrived.";
}
