# Imposter Vb2

A pass-the-phone word game in English and Farsi (نفوذی). Everyone gets the same
secret word, except the imposter(s), who get a similar one. Give one-word clues
for 2 rounds, then vote.

- 3–10 players. 1 imposter up to 6 players, up to 2 with 7–8, up to 3 with 9–10.
- Levels: Easy (quite different words), Medium (related), Hard (very close), Mixed.
- 5 categories plus Everything; pick one or several. 180 word pairs, each in both languages.
- No pair repeats until every pair in your chosen selection has been played.
- Works offline. The back button and app switching never re-show an earlier player's word.

## Files

| File | What it is |
|------|------------|
| `index.html` | The whole game. Works on its own, even opened straight from a phone. |
| `manifest.webmanifest`, `sw.js`, `icon-*.png` | Make it installable with a home-screen icon and offline play, once it is on a website. |

## Put it online for free (GitHub Pages)

Your site will be at `https://<your-github-name>.github.io/imposter-vb2/`.

1. On github.com, click **+ → New repository**. Name it `imposter-vb2`, set it to
   **Public**, and click **Create repository**.
2. Click **uploading an existing file**, drag in all the files from this folder
   (`index.html`, `manifest.webmanifest`, `sw.js`, the three `icon-*.png` files),
   and click **Commit changes**.
3. Go to **Settings → Pages**. Under **Branch**, pick `main` and `/ (root)`, then **Save**.
4. After a minute or two the link appears at the top of the Pages settings.

To update the game later, upload the new `index.html` the same way.

Alternative: Netlify Drop (app.netlify.com/drop). Drag this folder onto the page,
create a free account to keep the site, then rename it to `imposter-vb2` for
`imposter-vb2.netlify.app`.

A custom name such as `impostervb2.com` costs roughly $10–15 a year from any
domain registrar, and both GitHub Pages and Netlify can use it for free.

## Install it on a phone (no app store needed)

- **iPhone:** open the site in Safari → Share → **Add to Home Screen**.
- **Android:** open the site in Chrome → menu → **Install app** (or Add to Home screen).

It then opens full screen with its own icon and works without internet.

## App stores

| Store | Cost | How |
|-------|------|-----|
| Google Play | $25 one time | Package the hosted site as an Android app with PWABuilder (pwabuilder.com) or Bubblewrap, then upload in the Play Console. |
| Apple App Store | $99 per year | Wrap the game with Capacitor (or PWABuilder's iOS package), build it in Xcode on a Mac, and submit in App Store Connect. Apple rejects apps that are only a website in a frame. This game runs fully offline from bundled files, which helps. Native touches such as haptics or sharing help more. |
| Cafe Bazaar (Iran) | Free developer account | The main Android store for Farsi-speaking players. Upload the same Android package. |

To sell it, either charge for the app or keep it free and sell extra word packs
as in-app purchases. Many apps are already called "Imposter", so choose a
distinctive store name and check it isn't taken.
