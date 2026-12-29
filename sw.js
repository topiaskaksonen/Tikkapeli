// Verkosta uusin versio, ilman nettiä viimeksi ladattu.
const CACHE = 'tikkapeli';
const FILES = ['./', 'silma.js', 'manifest.json', 'icon.png'];
self.addEventListener('install', (e) => {
  e.waitUntil(caches.open(CACHE).then((c) => c.addAll(FILES.map((f) => new Request(f, { cache: 'reload' })))).then(() => self.skipWaiting()));
});
self.addEventListener('activate', (e) => e.waitUntil(self.clients.claim()));
self.addEventListener('fetch', (e) => {
  if (e.request.method !== 'GET' || !e.request.url.startsWith('http')) return;
  e.respondWith((async () => {
    const cache = await caches.open(CACHE);
    const saved = await cache.match(e.request);
    // Omat tiedostot tarkistetaan aina palvelimelta: selaimen välimuisti pitäisi vanhaa versiota 10 minuuttia.
    const own = new URL(e.request.url).origin === location.origin, signal = AbortSignal.timeout(saved ? 5000 : 30000);
    const net = (own ? fetch(e.request.url, { cache: 'no-cache', signal }) : fetch(e.request, { signal })).then((r) => {
      if (r.ok || r.type === 'opaque') cache.put(e.request, r.clone());
      return r;
    });
    return saved ? net.catch(() => saved) : net;
  })());
});
