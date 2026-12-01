/* Rekent het design buiten de UI-thread, zodat de pagina niet vastloopt
 * op langere sequenties (3 kb kost een paar seconden). */
importScripts('engine.js');

self.onmessage = function (e) {
  var msg = e.data || {};
  try {
    var t0 = Date.now();
    var r = LampCrispr.runWithNotes(msg.seq, msg.opts || {});
    self.postMessage({
      ok: true, id: msg.id, ms: Date.now() - t0,
      sets: r.sets, notes: r.notes
    });
  } catch (err) {
    self.postMessage({
      ok: false, id: msg.id,
      error: (err && err.message) ? err.message : String(err)
    });
  }
};
