/* lampcrispr engine 0.1.0 - JS-port van de Python-versie.
 *
 * Doel: bit-voor-bit dezelfde uitkomsten als lampcrispr/*.py. Daarom staan
 * de lusvolgordes, afrondingen en strafformules hier letterlijk zoals in
 * Python, ook waar JS het korter zou kunnen. Insertieorde van dicts is in
 * Python betekenisvol voor gelijke scores, dus hier overal Map, nooit {}.
 */
(function (root) {
  'use strict';

  // ======================================================================
  // thermo
  // ======================================================================

  var R = 1.9872; // cal/(mol*K)

  var NN = {
    AA: [-7.9, -22.2], TT: [-7.9, -22.2],
    AT: [-7.2, -20.4],
    TA: [-7.2, -21.3],
    CA: [-8.5, -22.7], TG: [-8.5, -22.7],
    GT: [-8.4, -22.4], AC: [-8.4, -22.4],
    CT: [-7.8, -21.0], AG: [-7.8, -21.0],
    GA: [-8.2, -22.2], TC: [-8.2, -22.2],
    CG: [-10.6, -27.2],
    GC: [-9.8, -24.4],
    GG: [-8.0, -19.9], CC: [-8.0, -19.9]
  };

  var NN_DG = {
    AA: -1.00, TT: -1.00,
    AT: -0.88,
    TA: -0.58,
    CA: -1.45, TG: -1.45,
    GT: -1.44, AC: -1.44,
    CT: -1.28, AG: -1.28,
    GA: -1.30, TC: -1.30,
    CG: -2.17,
    GC: -2.24,
    GG: -1.84, CC: -1.84
  };

  var INIT_GC = [0.1, -2.8];
  var INIT_AT = [2.3, 4.1];

  var COMP = {
    A: 'T', C: 'G', G: 'C', T: 'A', U: 'A', N: 'N',
    R: 'Y', Y: 'R', S: 'S', W: 'W', K: 'M', M: 'K',
    B: 'V', D: 'H', H: 'D', V: 'B'
  };

  function revcomp(seq) {
    var out = '';
    for (var i = seq.length - 1; i >= 0; i--) {
      out += COMP[seq[i]] || 'N';
    }
    return out;
  }

  /* Afronden zoals Python's round(): correct afgerond op de exacte binaire
   * waarde. toFixed doet dat; een eerdere versie vermenigvuldigde met 10^n en
   * behandelde alles binnen 1e-9 van de helft als gelijkspel, waardoor
   * waarden net onder de helft de verkeerde kant op gingen. */
  function rnd(x, n) {
    if (!isFinite(x)) return x;
    /* Python's round() rondt een exacte decimale helft naar even; toFixed
     * rondt die van nul af. Of het echt een helft is moet uit de werkelijke
     * waarde van de double blijken: x * 10^n vermenigvuldigen rondt zelf al
     * af, waardoor 3.7295 (in werkelijkheid 3.72949999...) ten onrechte als
     * helft zou gelden. */
    var abs = Math.abs(x);
    var s = abs.toPrecision(20);
    if (s.indexOf('e') < 0) {
      var punt = s.indexOf('.');
      if (punt >= 0) {
        var dec = s.slice(punt + 1);
        if (dec.length > n && dec.charAt(n) === '5' &&
            /^0*$/.test(dec.slice(n + 1))) {
          var f = Math.pow(10, n);
          var fl = Math.floor(abs * f);
          var even = (fl % 2 === 0) ? fl : fl + 1;
          var uit = even / f;
          return x < 0 ? -uit : uit;
        }
      }
    }
    var r = Number(x.toFixed(n));
    return r === 0 ? 0 : r;
  }


  var _gcCache = new Map();
  function gcPercent(seq) {
    var hit = _gcCache.get(seq);
    if (hit !== undefined) return hit;
    if (!seq.length) return 0;
    var n = 0;
    for (var i = 0; i < seq.length; i++) {
      if (seq[i] === 'G' || seq[i] === 'C') n++;
    }
    var val = 100 * n / seq.length;
    _gcCache.set(seq, val);
    return val;
  }

  var _hsCache = new Map();
  function enthalpyEntropy(seq) {
    var hit = _hsCache.get(seq);
    if (hit !== undefined) return hit;
    var dh = 0, ds = 0, i, p;
    for (i = 0; i < seq.length - 1; i++) {
      p = NN[seq.substr(i, 2)];
      if (p) { dh += p[0]; ds += p[1]; }
    }
    var ends = [seq[0], seq[seq.length - 1]];
    for (i = 0; i < 2; i++) {
      p = (ends[i] === 'G' || ends[i] === 'C') ? INIT_GC : INIT_AT;
      dh += p[0]; ds += p[1];
    }
    var val = [dh, ds];
    _hsCache.set(seq, val);
    return val;
  }

  var _tmCache = new Map();
  function tm(seq, dnac_nM, na_mM, mg_mM, dntp_mM) {
    dnac_nM = dnac_nM === undefined ? 250 : dnac_nM;
    na_mM = na_mM === undefined ? 50 : na_mM;
    mg_mM = mg_mM === undefined ? 0 : mg_mM;
    dntp_mM = dntp_mM === undefined ? 0 : dntp_mM;
    var key = seq + '|' + dnac_nM + '|' + na_mM + '|' + mg_mM + '|' + dntp_mM;
    var hit = _tmCache.get(key);
    if (hit !== undefined) return hit;
    if (seq.length < 2) return NaN;

    var hs = enthalpyEntropy(seq);
    var naEq = na_mM;
    var freeMg = Math.max(mg_mM - dntp_mM, 0);
    if (freeMg > 0) naEq += 120 * Math.sqrt(freeMg);
    var na = Math.max(naEq, 1e-3) / 1000;

    var dsCorr = hs[1] + 0.368 * (seq.length - 1) * Math.log(na);
    var ct = dnac_nM * 1e-9;
    var val = (hs[0] * 1000) / (dsCorr + R * Math.log(ct)) - 273.15;
    _tmCache.set(key, val);
    return val;
  }

  var DG_REF_C = 37.0;
  var NN_DS_GEM = (function () {
    var som = 0, n = 0;
    for (var k in NN) { som += NN[k][1]; n++; }
    return som / n;
  })();

  /* Stapelingsenergie bij `tempC`: dG(T) = dH - T*dS. Bij precies 37 C de
   * afgeronde literatuurwaarde uit NN_DG, zodat oude getallen reproduceerbaar
   * blijven. Een LAMP-reactie draait op 65 C, en dat scheelt ~0,6 kcal/mol
   * per gestapeld paar. */
  function nnDg(pair, tempC) {
    if (tempC === undefined || tempC === DG_REF_C) return NN_DG[pair] || 0;
    var e = NN[pair];
    if (!e) return 0;
    return e[0] - (tempC + 273.15) * e[1] / 1000.0;
  }

  /* De -4,0 van NEB en Eiken hoort bij 37 C; schuif hem mee. */
  function dgEndThreshold(ref, n, tempC) {
    if (tempC === undefined || tempC === DG_REF_C) return ref;
    return ref - (tempC - DG_REF_C) * (n - 1) * NN_DS_GEM / 1000.0;
  }

  function dgEnd(seq, n, threePrime, tempC) {
    n = n === undefined ? 5 : n;
    var sub = threePrime === false ? seq.slice(0, n) : seq.slice(-n);
    var total = 0;
    for (var i = 0; i < sub.length - 1; i++) {
      total += nnDg(sub.substr(i, 2), tempC);
    }
    return total;
  }

  var _hpCache = new Map();
  /* Langste reeks G/C in de laatste `window` nt van het 3'-eind. NEB raadt
   * een GC-klem aan in de laatste zes basen, maar waarschuwt tegen meer dan
   * drie G's of C's achter elkaar aan dat eind. */
  function gcRun3p(seq, window) {
    window = window === undefined ? 6 : window;
    var staart = seq.toUpperCase().slice(-window);
    var best = 0, nu = 0;
    for (var i = 0; i < staart.length; i++) {
      nu = (staart[i] === 'G' || staart[i] === 'C') ? nu + 1 : 0;
      if (nu > best) best = nu;
    }
    return best;
  }

  function maxHomopolymer(seq) {
    var hit = _hpCache.get(seq);
    if (hit !== undefined) return hit;
    var best = 1, run = 1;
    for (var i = 1; i < seq.length; i++) {
      run = seq[i] === seq[i - 1] ? run + 1 : 1;
      if (run > best) best = run;
    }
    var val = seq.length ? best : 0;
    _hpCache.set(seq, val);
    return val;
  }

  var _scCache = new Map();
  function maxSelfComplement(seq, minLen) {
    minLen = minLen === undefined ? 4 : minLen;
    var key = seq + '|' + minLen;
    var hit = _scCache.get(key);
    if (hit !== undefined) return hit;
    var rc = revcomp(seq);
    var n = seq.length;
    var best = 0;
    var prev = new Int32Array(n + 1);
    var cur = new Int32Array(n + 1);
    for (var i = 1; i <= n; i++) {
      cur.fill(0);
      for (var j = 1; j <= n; j++) {
        if (seq[i - 1] === rc[j - 1]) {
          cur[j] = prev[j - 1] + 1;
          if (cur[j] > best) best = cur[j];
        }
      }
      var swap = prev; prev = cur; cur = swap;
    }
    var val = best >= minLen ? best : 0;
    _scCache.set(key, val);
    return val;
  }

  /* Twee oligo's kunnen aan elkaar plakken. Hoe erg dat is hangt niet af van
   * het aantal basen maar van de vrije energie: vier GC-paren zijn ruim twee
   * keer zo stabiel als vier AT-paren. */
  var PAAR = { AT: 1, TA: 1, GC: 1, CG: 1 };

  function stackDg(a, b, tempC) {
    var beste = 0, huidig = 0, vorigPaar = false;
    for (var i = 0; i < a.length; i++) {
      if (PAAR[a.charAt(i) + b.charAt(i)]) {
        if (vorigPaar) {
          huidig += nnDg(a.charAt(i - 1) + a.charAt(i), tempC);
          if (huidig < beste) beste = huidig;
        } else {
          huidig = 0;
        }
        vorigPaar = true;
      } else {
        vorigPaar = false;
        huidig = 0;
      }
    }
    return beste;
  }

  /* Sterkste dimeer tussen a en b: [algemeen, met een 3'-eind erbij]. */
  function dimerDg(a, b, threePrimeWindow, tempC) {
    threePrimeWindow = threePrimeWindow === undefined ? 5 : threePrimeWindow;
    a = a.toUpperCase();
    var bRev = b.toUpperCase().split('').reverse().join('');
    var beste = 0, beste3p = 0;
    for (var v = -(bRev.length - 1); v < a.length; v++) {
      var sa = '', sb = '', raakt = false, aantal = 0;
      for (var i = 0; i < a.length; i++) {
        var j = i - v;
        if (j >= 0 && j < bRev.length) {
          sa += a.charAt(i);
          sb += bRev.charAt(j);
          aantal++;
          if (i >= a.length - threePrimeWindow ||
              (bRev.length - 1 - j) >= b.length - threePrimeWindow) {
            raakt = true;
          }
        }
      }
      if (aantal < 2) continue;
      var dg = stackDg(sa, sb, tempC);
      if (dg < beste) beste = dg;
      if (raakt && dg < beste3p) beste3p = dg;
    }
    return [rnd(beste, 2), rnd(beste3p, 2)];
  }

  /* Sterkste haarspeld in een oligo. */
  function hairpinDg(seq, minLus, tempC) {
    minLus = minLus === undefined ? 3 : minLus;
    seq = seq.toUpperCase();
    var beste = 0, n = seq.length;
    for (var i = 0; i < n; i++) {
      for (var j = i + minLus + 1; j < n; j++) {
        var dg = 0, k = 0;
        while (i - k >= 0 && j + k < n &&
               PAAR[seq.charAt(i - k) + seq.charAt(j + k)]) {
          if (k > 0) {
            dg += nnDg(seq.charAt(i - k) + seq.charAt(i - k + 1), tempC);
            if (dg < beste) beste = dg;
          }
          k++;
        }
      }
    }
    return rnd(beste, 2);
  }

  /* Sterkste haarspeld waarvan de stam het 3'-eind betrekt. NEB (figuur 8):
   * een haarspeld midden in een primer is meestal onschuldig, maar een die
   * het 3'-eind vastzet kan verlengd worden en zichzelf vermenigvuldigen. */
  function hairpin3pDg(seq, minLus, tempC, window) {
    minLus = minLus === undefined ? 3 : minLus;
    window = window === undefined ? 3 : window;
    seq = seq.toUpperCase();
    var beste = 0, n = seq.length;
    for (var i = 0; i < n; i++) {
      for (var j = i + minLus + 1; j < n; j++) {
        var dg = 0, k = 0;
        while (i - k >= 0 && j + k < n &&
               PAAR[seq.charAt(i - k) + seq.charAt(j + k)]) {
          if (k > 0) {
            dg += nnDg(seq.charAt(i - k) + seq.charAt(i - k + 1), tempC);
            if (dg < beste && (j + k) >= n - window) beste = dg;
          }
          k++;
        }
      }
    }
    return rnd(beste, 2);
  }

  /* Aantal haarspelden met een stam onder `drempel`. NEB (figuur 10): wat een
   * slechte set onderscheidt is niet de sterkste structuur maar het aantal. */
  function hairpinCount(seq, drempel, minLus, tempC) {
    minLus = minLus === undefined ? 3 : minLus;
    seq = seq.toUpperCase();
    var n = seq.length, aantal = 0;
    for (var i = 0; i < n; i++) {
      for (var j = i + minLus + 1; j < n; j++) {
        var dg = 0, k = 0;
        while (i - k >= 0 && j + k < n &&
               PAAR[seq.charAt(i - k) + seq.charAt(j + k)]) {
          if (k > 0) {
            dg += nnDg(seq.charAt(i - k) + seq.charAt(i - k + 1), tempC);
            if (dg <= drempel) { aantal++; break; }
          }
          k++;
        }
      }
    }
    return aantal;
  }

  /* Aantal uitlijningen tussen a en b met een dG onder `drempel`. */
  function dimerCount(a, b, drempel, tempC) {
    a = a.toUpperCase();
    var bRev = b.toUpperCase().split('').reverse().join('');
    var aantal = 0;
    for (var v = -(bRev.length - 1); v < a.length; v++) {
      var sa = '', sb = '', n = 0;
      for (var i = 0; i < a.length; i++) {
        var j = i - v;
        if (j >= 0 && j < bRev.length) { sa += a.charAt(i); sb += bRev.charAt(j); n++; }
      }
      if (n < 2) continue;
      if (stackDg(sa, sb, tempC) <= drempel) aantal++;
    }
    return aantal;
  }

  // ======================================================================
  // instellingen
  // ======================================================================

  function lampDefaults() {
    return {
      /* Ondergrens 18 nt: een 16-mer komt in een humaan genoom naar
       * verwachting ~1,4 keer voor (4^16 = 4,3e9 tegen 6,2e9 posities op
       * beide strengen), een 18-mer 0,09 keer. Korter is daarmee een
       * specificiteitsrisico bij een humane achtergrond; de 41 gepubliceerde
       * sets hebben een mediane lengte van 20 nt. */
      /* Bovengrens 25 nt: 68 van de 302 gepubliceerde primers (23%) is
       * langer dan 22 nt, bij F1c 14/41 en bij LB 12/29. Langer maken is de
       * gangbare manoeuvre op een AT-rijk target. */
      len_f3: [18, 25], len_f2: [18, 25], len_f1: [18, 25], len_loop: [18, 26],
      /* Geijkt op 41 gepubliceerde LAMP-sets bij exact deze condities
       * (50 mM Na+, geen Mg2+, 250 nM oligo). Andere condities vragen andere
       * vensters: met 8 mM Mg2+ stijgt elke Tm ongeveer 10 graden. */
      tm_outer: [50.0, 60.0], tm_mid: [52.0, 64.0], tm_inner: [56.0, 67.0],
      tm_loop: [54.0, 63.0], tm_loop_relaxed: [48.0, 68.0],
      /* De strafterm trekt naar het midden van het venster. Zakt bij een
       * lagere reactietemperatuur alleen de ondergrens, dan verschuift dat
       * midden en zou de zoeker alsnog de zwakste primers voortrekken. Deze
       * verschuiving zet het optimum terug op de 65 C-waarde. */
      tm_opt_shift: 0.0,
      gc: [30.0, 70.0], max_homopolymer: 4,
      /* NEB: hoogstens 3 G's of C's achter elkaar aan het 3'-eind.
       * Straffen, niet afkeuren: 5% van de gepubliceerde primers
       * heeft er meer. */
      gc_run_3p_max: 3, gc_run_3p_penalty: 0.25,
      /* -4,0 is de drempel van Primer Explorer en de NEB-tool; op de 220
       * gepubliceerde primers met een vrij 3'-eind faalt er precies een, en op
       * een willekeurig target verdwijnt 3-6% van de kandidaten zonder dat er
       * een set wegvalt. */
      /* Alle dG's worden bij deze temperatuur gerekend; een LAMP-reactie
       * draait op 65 C, niet op 37. Volgt de reactietemperatuur. */
      dg_temp: 65.0,
      /* Drempel bij 37 C zoals NEB en Eiken hem opgeven; schuift mee met
       * dg_temp (zie dgEndThreshold). */
      dg_end_max: -4.0,
      /* NEB rekent dit over de laatste 6 nt, niet 5. */
      dg_end_len: 6,
      /* Het 5'-eind van F1c/B1c wordt in FIP/BIP het eind dat de lus vormt,
       * dus daar telt stabiliteit; bij de andere primers is het 3'-eind het
       * eind dat verlengd wordt en dat dekt dg_end_max al af. Primer Explorer
       * en de NEB-tool hanteren hier -4,0. Op 82 gepubliceerde F1c/B1c-primers
       * haalt 100% die drempel en blijven alle 41 sets overeind; dezelfde eis
       * op alle primers zou 8 van de 41 sets wegstrepen. */
      dg_end5_max: -4.0,
      f2_to_f1: [55, 90], gap_f3_f2: [0, 60], amplicon: [120, 200],
      core: [0, 100], max_f3_b3: 300, loop_room_any: 0, dedupe_grid: 4,
      dnac_nM: 250.0, na_mM: 50.0, mg_mM: 0.0, dntp_mM: 0.0,
      /* De condities waarbij de Tm-vensters hierboven geijkt zijn; wijkt de
       * reactie hiervan af, dan schuiven de vensters mee (zie saltShift). */
      cal_dnac_nM: 250.0, cal_na_mM: 50.0, cal_mg_mM: 0.0, cal_dntp_mM: 0.0,
      per_anchor: 25, per_pos: 8, max_sets: 1500, max_half_sets: 1500,
      /* 0 = geen afstandseis tussen getoonde sets: de beste regio mag de
       * hele lijst vullen. Bijna-gelijke sets zijn al weggedund door
       * dedupe_grid. Hoger zetten geeft juist spreiding over het target. */
      min_separation: 0,
      /* p90 over 41 gepubliceerde sets: daaronder zit 10% van wat aantoonbaar
       * werkt. Melden, niet afkeuren. */
      dimer_warn_dg: -12.0, hairpin_warn_dg: -7.0,
      /* Hoeveel van de LAMP-ranglijst nog door de dimeerweging gaat; dat is
       * te duur voor duizenden sets (~5 ms per set). */
      duplex_pool: 400,
      /* Geijkte banden: [vrijLo, vrijHi, randLo, randHi], zie bandPen.
       * Uitgerekend door validation/calibrate.py over 41 gepubliceerde sets;
       * die meldt het zodra deze waarden ervan afwijken. */
      band_tm_outer: [52.4, 56.4, 51.3, 57.3],
      band_tm_mid: [55.6, 60.0, 53.8, 62.3],
      band_tm_inner: [59.3, 63.7, 58.0, 64.8],
      band_tm_loop: [57.5, 61.9, 56.2, 63.0],
      w_tm: 0.5,
      band_len_outer: [18.0, 20.0, 17.0, 23.0],
      band_len_mid: [19.0, 21.0, 17.1, 24.0],
      band_len_inner: [20.2, 23.0, 19.0, 25.0],
      band_len_loop: [18.8, 24.0, 17.0, 25.0],
      w_len: 0.25,
      /* De Tm-ladder binnen een set. De absolute banden zeggen hier niets
       * over: binnen een band is elke plek even goed, dus F1c 57,0 met F2
       * 57,3 scoorde even goed als F1c 60 met F2 54. In de praktijk doet
       * niemand dat: over 41 gepubliceerde sets ligt F1c mediaan 3,7 C boven
       * F2 en B1c 4,4 C boven B2, en maar 7% resp. 2% zit op nul of lager.
       * De F1c:F1-duplex is de steel van de dumbbell en moet bij 65 C dicht
       * blijven; F2 is alleen een gewone primer. Omhoog geen grens. */
      band_tm_gap_f: [1.8, 99.0, -0.5, 99.0],
      band_tm_gap_b: [1.8, 99.0, 0.3, 99.0],
      /* F1c/B1c boven F3/B3 is de sterkste relatie in de dataset: over 41
       * sets ligt F3 nooit boven F1c en B3 vrijwel nooit boven B1c. De
       * absolute vensters overlappen, dus ze dwingen dit niet af. */
      band_tm_gap_of: [6.2, 99.0, 3.4, 99.0],
      band_tm_gap_ob: [5.8, 99.0, 4.2, 99.0],
      /* LF/LB ten opzichte van hun middelste primer. Op werkconcentratie
       * liggen ze er iets onder, want LF/LB zitten op 0,4 uM en F2/B2 op
       * 1,6 uM. Naar boven geen grens. */
      band_tm_gap_lf: [0.0, 99.0, -3.0, 99.0],
      band_tm_gap_lb: [0.0, 99.0, -3.0, 99.0],
      w_tm_gap: 0.5,
      /* Symmetrie binnen een paar. NEB: "the Tm of core LAMP primer pairs
       * such as F2/B2, F1c/B1c, and F3/B3 should be closely related". De
       * absolute banden zeggen daar niets over - F1c op 59,4 en B1c op 63,2
       * vallen allebei binnen de inner-band - maar in 41 gepubliceerde sets
       * liggen F1c en B1c mediaan 1,2 C uit elkaar en zit maar 1 van de 41
       * op 3,8 of meer. */
      band_tm_sym_inner: [0.0, 1.8, 0.0, 3.1],
      band_tm_sym_mid: [0.0, 2.7, 0.0, 4.0],
      band_tm_sym_outer: [0.0, 1.2, 0.0, 2.4],
      band_tm_sym_loop: [0.0, 1.7, 0.0, 3.7],
      w_tm_sym: 0.5,
      band_gc: [42.1, 57.1, 33.3, 64.7], w_gc: 0.25,
      /* Eindstabiliteit is gradueel, geen drempel. NEB: "the more negative
       * the dG is, the more often primers anneal to the template". De harde
       * drempel laat bij 65 C vrijwel alles door, dus zonder deze band
       * stuurde niets naar stabiele einden. */
      band_dg3: [-99.0, -3.4, -99.0, -3.0],
      band_dg5: [-99.0, -3.7, -99.0, -2.7],
      w_dg_end: 0.5,
      /* F2->F1c op de literatuurmaat: 5'-eind F2 tot 5'-eind van de
       * F1c-REGIO op het template. Dat is de 40-60 nt van Eiken. */
      band_f2f1_f: [41.0, 54.0, 40.0, 60.0],
      band_f2f1_b: [50.0, 60.0, 41.0, 61.0],
      w_f2f1: 1.0,
      band_gap_f: [0.0, 12.0, 0.0, 19.0],
      band_gap_b: [2.0, 12.0, 0.0, 20.0],
      w_gap: 0.5,
      band_loop_room: [23.0, 37.8, 20.0, 42.0], w_loop_room: 0.5,
      band_amplicon: [120.0, 160.0, 110.0, 176.0], w_amplicon: 1.0,
      /* Zwaarder dan de andere afstanden: sinds het gat F3->F2 binnen 0-60
       * niet meer gestuurd wordt, is dit het enige dat die gaten begrenst. */
      band_f3b3: [194.0, 216.0, 187.0, 235.0], w_f3b3: 1.5,
      band_core: [0.0, 12.0, 0.0, 28.0], w_core: 1.0,
      /* Alles hieronder bij dg_temp (65 C), niet bij 37. Zie nnDg. */
      band_dimer: [-4.5, 0.0, -7.4, 0.0], w_dimer: 0.75,
      dimer_load_drempel: -2.0,
      band_dimer_load: [-2.4, 0.0, -3.0, 0.0], w_dimer_load: 0.75,
      band_hairpin: [-3.1, 0.0, -5.0, 0.0], w_hairpin: 0.25,
      /* Een haarspeld die het 3'-eind vastzet kan verlengd worden en zichzelf
       * vermenigvuldigen (NEB figuur 8); die weegt zwaarder dan de sterkste
       * haarspeld in het algemeen. */
      band_hairpin_3p: [-2.3, 0.0, -3.0, 0.0], w_hairpin_3p: 0.75,
      /* NEB figuur 10: het AANTAL structuren onder -3 kcal/mol bij 65 C
       * onderscheidt een set met een oplopende basislijn van een goede. */
      structuur_drempel: -3.0,
      band_hairpin_count: [0.0, 2.0, 0.0, 4.0], w_hairpin_count: 0.5,
      band_dimer_count: [0.0, 16.0, 0.0, 22.0], w_dimer_count: 0.5,
      /* De core is de regio tussen F1c en B1c: het enkelstrengs stuk tussen
       * de twee haarspelden, NIET de steel (dat is de F1c:F1-duplex, dus de
       * F1c-primer zelf). Geen studie meet de F1c-B1c afstand tegen
       * amplificatiesnelheid, dus stuurt band_core puur op de gepubliceerde
       * praktijk: mediaan 8 nt, p75 12, p95 28, maximaal 32. */
      loop_penalty: 6.0, want_loops: 2
    };
  }

  /* De vensters horen bij een LAMP van 65 C. De eis is dat primers annealen
   * bij de reactietemperatuur, niet dat ze er precies op smelten: een primer
   * met een Tm ruim boven de reactie anneal t prima. Bij afkoelen zakt daarom
   * alleen de ondergrens mee en blijft de bovengrens staan, zodat primers van
   * normale lengte toegestaan blijven; het optimum blijft op de 65 C-waarde
   * (tm_opt_shift). Dat sluit aan op wat gepubliceerde assays doen: sets die
   * bij 56 tot 60 C draaien hebben een mediane primerlengte van 19 nt en een
   * mediane Tm van 56,6 C, tegen 20 nt en 56,9 C bij 63 tot 65 C. Boven 65 C
   * schuift alles wel mee: dan heb je stabielere primers nodig. */
  function windowsForTemp(reactionTemp) {
    var d = reactionTemp - 65.0;
    var base = lampDefaults();
    var velden = ['tm_outer', 'tm_mid', 'tm_inner', 'tm_loop',
                  'tm_loop_relaxed'];
    var uit = {};
    for (var i = 0; i < velden.length; i++) {
      var f = velden[i];
      uit[f] = d > 0 ? [base[f][0] + d, base[f][1] + d]
                     : [base[f][0] + d, base[f][1]];
    }
    /* alleen de ondergrens zakt, dus het midden zakt met d/2: terugzetten */
    uit.tm_opt_shift = d > 0 ? 0.0 : -d / 2.0;
    return uit;
  }

  /* De Tm-vensters horen bij vaste condities (50 mM Na+, geen Mg2+, 250 nM).
   * Verandert iemand die, dan schuift elke Tm mee: met 8 mM Mg2+ ruim 10
   * graden. Met onveranderde vensters zou de zoeker dan 10 graden zwakkere
   * primers kiezen zonder dat er iets zichtbaar misgaat. Daarom schuiven de
   * vensters even hard mee als de Tm van een representatieve LAMP-primer. */
  var REF_OLIGO = 'ACGTGACCTGATCGAATCGGTT';   /* 22 nt, 50% GC */
  var TM_VELDEN = ['tm_outer', 'tm_mid', 'tm_inner', 'tm_loop',
                   'tm_loop_relaxed'];

  function saltShift(st) {
    return tm(REF_OLIGO, st.dnac_nM, st.na_mM, st.mg_mM, st.dntp_mM)
         - tm(REF_OLIGO, st.cal_dnac_nM, st.cal_na_mM, st.cal_mg_mM,
              st.cal_dntp_mM);
  }

  function effectiveWindows(st) {
    var d = saltShift(st);
    var uit = {};
    for (var i = 0; i < TM_VELDEN.length; i++) {
      var f = TM_VELDEN[i];
      uit[f] = [rnd(st[f][0] + d, 2), rnd(st[f][1] + d, 2)];
    }
    return uit;
  }

  function withSaltWindows(st) {
    var d = saltShift(st);
    if (Math.abs(d) < 0.005) return st;
    var uit = {};
    for (var k in st) { if (st.hasOwnProperty(k)) uit[k] = st[k]; }
    var w = effectiveWindows(st);
    for (var f in w) { if (w.hasOwnProperty(f)) uit[f] = w[f]; }
    uit.cal_na_mM = st.na_mM;
    uit.cal_mg_mM = st.mg_mM;
    uit.cal_dntp_mM = st.dntp_mM;
    uit.cal_dnac_nM = st.dnac_nM;
    return uit;
  }

  function tmOf(st, seq) {
    return tm(seq, st.dnac_nM, st.na_mM, st.mg_mM, st.dntp_mM);
  }

  // ======================================================================
  // oligo-kandidaten
  // ======================================================================

  function mkOligo(name, start, end, strand, seq, t, gc, dg3, penalty) {
    return {
      name: name, start: start, end: end, strand: strand, seq: seq,
      tm: t, gc: gc, dg3: dg3, penalty: penalty, relaxed: false,
      length: end - start
    };
  }

  /* Straf met een vlakke bodem: binnen [vrijLo, vrijHi] kost de maat niets,
   * op randLo/randHi kost hij precies `gewicht`, en daarbuiten loopt hij in
   * hetzelfde tempo door. De vrije band is p25-p75 van 41 gepubliceerde sets,
   * de rand p5-p95 (validation/calibrate.py). Zo stuurt de score op een
   * gebied in plaats van op een punt. */
  /* Primers zitten er niet in gelijke hoeveelheden in. De standaard van NEB
   * en Eiken is 8 : 2 : 1 - FIP/BIP 1,6 uM, LF/LB 0,4 uM, F3/B3 0,2 uM -
   * omdat ze verschillend werk doen. Die factor 8 verschuift de Tm: op een
   * gemeenschappelijke 250 nM rekenen maakt de ladder in de buis ongeveer 3 C
   * vlakker dan hij is (F1c - F3 wordt dan +3,5 in plaats van +6,3 C over 41
   * gepubliceerde sets). Vensters en banden zijn geijkt op de werkconcentratie
   * per rol. */
  var CONC_FACTOR = { outer: 0.8, mid: 6.4, inner: 6.4, loop: 1.6 };
  function concFor(st, rol) { return st.dnac_nM * CONC_FACTOR[rol]; }
  function tmOfRole(st, seq, rol) {
    return tm(seq, concFor(st, rol), st.na_mM, st.mg_mM, st.dntp_mM);
  }

  function bandPen(v, vrijLo, vrijHi, randLo, randHi, gewicht) {
    if (gewicht === undefined) gewicht = 1.0;
    if (vrijLo <= v && v <= vrijHi) return 0.0;
    var span;
    if (v < vrijLo) {
      span = vrijLo - randLo;
      return span > 0 ? gewicht * (vrijLo - v) / span : 0.0;
    }
    span = randHi - vrijHi;
    return span > 0 ? gewicht * (v - vrijHi) / span : 0.0;
  }
  function bandOf(b, v, gewicht) {
    return bandPen(v, b[0], b[1], b[2], b[3], gewicht);
  }

  var ROL_VAN = { F3: 'outer', B3: 'outer', F2: 'mid', B2: 'mid',
                  F1: 'inner', B1: 'inner', LF: 'loop', LB: 'loop' };
  /* De Tm-vensters zoals ze in de instellingen staan, dus voor zout- of
   * temperatuurcorrectie. Verschilt het meegegeven venster hiervan, dan is
   * dat een verschuiving en schuift de geijkte band evenveel mee. */
  var IJK_VENSTER = { outer: [50.0, 60.0], mid: [52.0, 64.0],
                      inner: [56.0, 67.0], loop: [54.0, 63.0] };

  function candidates(seq, name, strand, lengths, tmWindow, st, lo, hi) {
    lo = lo === undefined ? 0 : lo;
    hi = hi === undefined ? seq.length : hi;
    var tmLo = tmWindow[0], tmHi = tmWindow[1];
    var rol = ROL_VAN[name];
    var bTm = st['band_tm_' + rol], bLen = st['band_len_' + rol];
    /* De banden zijn gemeten bij de ijkcondities en bij 65 C; schuift het
     * venster, dan schuift de band evenveel mee. */
    var tmMidCal = (IJK_VENSTER[rol][0] + IJK_VENSTER[rol][1]) / 2;
    var verschuif = (tmLo + tmHi) / 2 + (st.tm_opt_shift || 0) - tmMidCal;
    var gcLo = st.gc[0], gcHi = st.gc[1];
    var out = [];
    for (var length = lengths[0]; length <= lengths[1]; length++) {
      for (var start = lo; start <= hi - length; start++) {
        var region = seq.substr(start, length);
        if (region.indexOf('N') !== -1) continue;
        var primer = strand === '+' ? region : revcomp(region);
        var gc = gcPercent(primer);
        if (!(gcLo <= gc && gc <= gcHi)) continue;
        if (maxHomopolymer(primer) > st.max_homopolymer) continue;
        var t = tmOfRole(st, primer, rol);
        if (!(tmLo <= t && t <= tmHi)) continue;
        var dg3 = dgEnd(primer, st.dg_end_len, true, st.dg_temp);
        /* De 3'-eis geldt alleen waar het 3'-eind ook echt verlengd wordt:
         * F3/B3, F2/B2 en LF/LB. Bij F1c/B1c ligt dat eind in FIP/BIP midden
         * in het molecuul; daar telt juist het 5'-eind, dat de lus vormt.
         * Zo doet Primer Explorer het ook. */
        var dg5 = dgEnd(primer, st.dg_end_len, false, st.dg_temp);
        if (name === 'F1' || name === 'B1') {
          if (dg5 > dgEndThreshold(st.dg_end5_max, st.dg_end_len, st.dg_temp))
            continue;
        } else if (dg3 > dgEndThreshold(st.dg_end_max, st.dg_end_len,
                                        st.dg_temp)) continue;
        var pen = bandPen(t, bTm[0] + verschuif, bTm[1] + verschuif,
                          bTm[2] + verschuif, bTm[3] + verschuif, st.w_tm);
        pen += bandOf(bLen, length, st.w_len);
        pen += bandOf(st.band_gc, gc, st.w_gc);
        // eindstabiliteit als graduele term naast de harde drempel
        pen += (name === 'F1' || name === 'B1')
          ? bandOf(st.band_dg5, dg5, st.w_dg_end)
          : bandOf(st.band_dg3, dg3, st.w_dg_end);
        if (name !== 'F1' && name !== 'B1') {
          var over = gcRun3p(primer) - st.gc_run_3p_max;
          if (over > 0) pen += over * st.gc_run_3p_penalty;
        }
        var sc = maxSelfComplement(primer, 5);
        if (sc) pen += (sc - 4) * 0.8;
        out.push(mkOligo(name, start, start + length, strand, primer,
                         rnd(t, 2), rnd(gc, 1), rnd(dg3, 2), rnd(pen, 3)));
      }
    }
    return out;
  }

  // ======================================================================
  // halve sets
  // ======================================================================

  function bestPerAnchor(cands, keyFn, keep) {
    var byk = new Map();
    for (var i = 0; i < cands.length; i++) {
      var k = keyFn(cands[i]);
      if (!byk.has(k)) byk.set(k, []);
      byk.get(k).push(cands[i]);
    }
    byk.forEach(function (lst) {
      lst.sort(function (a, b) { return a.penalty - b.penalty; });
      if (lst.length > keep) lst.length = keep;
    });
    return byk;
  }

  /* Beste buitenste primer (F3/B3) per positie van de middenprimer. Per
   * F2-positie overleeft er precies een - op de demo mediaan een uit 249
   * kandidaten. Dat kan omdat F3/B3 maar van twee dingen afhangen: hun eigen
   * kwaliteit en het gat naar F2/B2; de F3-B3 lengte en de dimeren zijn
   * set-criteria die hier nog niet bekend zijn. Het gat wordt met dezelfde
   * band gewogen als in de setscore; hier stond eerder een losse regel
   * (0,02 per nt boven 20) die daar niet mee strookte. */
  function outerLookup(byk, maxAnchor, gap, forward, band, gewicht) {
    var gLo = gap[0], gHi = gap[1];
    band = band || [0.0, 12.0, 0.0, 19.0];
    gewicht = gewicht === undefined ? 0.5 : gewicht;
    var out = new Map();
    for (var anchor = 0; anchor <= maxAnchor; anchor++) {
      var best = null;
      var from = forward ? anchor - gHi : anchor + gLo;
      var to = forward ? anchor - gLo : anchor + gHi;
      for (var pos = from; pos <= to; pos++) {
        var lst = byk.get(pos);
        if (!lst) continue;
        for (var i = 0; i < lst.length; i++) {
          var o = lst[i];
          var gapLen = forward ? (anchor - pos) : (pos - anchor);
          var pen = o.penalty + bandOf(band, gapLen, gewicht);
          if (best === null || pen < best.penalty) {
            best = mkOligo(o.name, o.start, o.end, o.strand, o.seq,
                           o.tm, o.gc, o.dg3, rnd(pen, 3));
          }
        }
      }
      if (best !== null) out.set(anchor, best);
    }
    return out;
  }

  /* Houd de globaal beste `limit` halve sets over. Bij lage
   * reactietemperaturen slagen veel meer primers voor het Tm-venster, waardoor
   * het aantal combinaties in de join ontploft; deze bovengrens houdt de
   * rekentijd vlak. De weggegooide helften zijn de slechtst scorende. */
  function capHalves(out, limit) {
    var total = 0;
    out.forEach(function (lst) { total += lst.length; });
    if (total <= limit) return out;
    var flat = [];
    out.forEach(function (lst, k) {
      for (var i = 0; i < lst.length; i++) flat.push([lst[i].penalty, k, i]);
    });
    flat.sort(function (a, b) {
      return (a[0] - b[0]) || (a[1] - b[1]) || (a[2] - b[2]);
    });
    var keep = new Set();
    for (var n = 0; n < limit && n < flat.length; n++) {
      keep.add(flat[n][1] + ':' + flat[n][2]);
    }
    var fresh = new Map();                 // oorspronkelijke volgorde bewaren
    out.forEach(function (lst, k) {
      var sub = [];
      for (var i = 0; i < lst.length; i++) {
        if (keep.has(k + ':' + i)) sub.push(lst[i]);
      }
      if (sub.length) fresh.set(k, sub);
    });
    return fresh;
  }

  function buildFHalf(seq, st) {
    var keep = st.per_pos;
    var f1ByEnd = bestPerAnchor(
      candidates(seq, 'F1', '-', st.len_f1, st.tm_inner, st),
      function (o) { return o.end; }, keep);
    var f2ByStart = bestPerAnchor(
      candidates(seq, 'F2', '+', st.len_f2, st.tm_mid, st),
      function (o) { return o.start; }, keep);
    var f3ByEnd = bestPerAnchor(
      candidates(seq, 'F3', '+', st.len_f3, st.tm_outer, st),
      function (o) { return o.end; }, keep);
    var f3Best = outerLookup(f3ByEnd, seq.length, st.gap_f3_f2, true,
                             st.band_gap_f, st.w_gap);

    var dLo = st.f2_to_f1[0], dHi = st.f2_to_f1[1];
    var out = new Map();
    f1ByEnd.forEach(function (f1List, e1) {
      for (var s2 = e1 - dHi; s2 <= e1 - dLo; s2++) {
        var f3 = f3Best.get(s2);
        if (!f3) continue;
        var f2List = f2ByStart.get(s2);
        if (!f2List) continue;
        for (var a = 0; a < f2List.length; a++) {
          var f2 = f2List[a];
          for (var b = 0; b < f1List.length; b++) {
            var f1 = f1List[b];
            if (f2.end > f1.start) continue;
            var loopRoom = f1.start - f2.end;
            var pen = f1.penalty + f2.penalty + f3.penalty
                      + bandOf(st.band_loop_room, loopRoom, st.w_loop_room)
                      + bandOf(st.band_f2f1_f, f1.start - f2.start, st.w_f2f1)
                      + bandOf(st.band_tm_gap_f, f1.tm - f2.tm, st.w_tm_gap)
                      + bandOf(st.band_tm_gap_of, f1.tm - f3.tm, st.w_tm_gap);
            // het gat F3->F2 zit al in f3.penalty, zie outerLookup
            if (!out.has(s2)) out.set(s2, []);
            out.get(s2).push({ outer: f3, mid: f2, inner: f1,
                               penalty: rnd(pen, 3) });
          }
        }
      }
    });
    out.forEach(function (lst) {
      lst.sort(function (x, y) { return x.penalty - y.penalty; });
      if (lst.length > st.per_anchor) lst.length = st.per_anchor;
    });
    return capHalves(out, st.max_half_sets);
  }

  function buildBHalf(seq, st) {
    var keep = st.per_pos;
    var b1ByStart = bestPerAnchor(
      candidates(seq, 'B1', '+', st.len_f1, st.tm_inner, st),
      function (o) { return o.start; }, keep);
    var b2ByEnd = bestPerAnchor(
      candidates(seq, 'B2', '-', st.len_f2, st.tm_mid, st),
      function (o) { return o.end; }, keep);
    var b3ByStart = bestPerAnchor(
      candidates(seq, 'B3', '-', st.len_f3, st.tm_outer, st),
      function (o) { return o.start; }, keep);
    var b3Best = outerLookup(b3ByStart, seq.length, st.gap_f3_f2, false,
                             st.band_gap_b, st.w_gap);

    var dLo = st.f2_to_f1[0], dHi = st.f2_to_f1[1];
    var out = new Map();
    b1ByStart.forEach(function (b1List, s1) {
      for (var e2 = s1 + dLo; e2 <= s1 + dHi; e2++) {
        var b3 = b3Best.get(e2);
        if (!b3) continue;
        var b2List = b2ByEnd.get(e2);
        if (!b2List) continue;
        for (var a = 0; a < b2List.length; a++) {
          var b2 = b2List[a];
          for (var b = 0; b < b1List.length; b++) {
            var b1 = b1List[b];
            if (b2.start < b1.end) continue;
            var loopRoom = b2.start - b1.end;
            var pen = b1.penalty + b2.penalty + b3.penalty
                      + bandOf(st.band_loop_room, loopRoom, st.w_loop_room)
                      + bandOf(st.band_f2f1_b, b2.end - b1.end, st.w_f2f1)
                      + bandOf(st.band_tm_gap_b, b1.tm - b2.tm, st.w_tm_gap)
                      + bandOf(st.band_tm_gap_ob, b1.tm - b3.tm, st.w_tm_gap);
            // het gat B2->B3 zit al in b3.penalty, zie outerLookup
            if (!out.has(e2)) out.set(e2, []);
            out.get(e2).push({ outer: b3, mid: b2, inner: b1,
                               penalty: rnd(pen, 3) });
          }
        }
      }
    });
    out.forEach(function (lst) {
      lst.sort(function (x, y) { return x.penalty - y.penalty; });
      if (lst.length > st.per_anchor) lst.length = st.per_anchor;
    });
    return capHalves(out, st.max_half_sets);
  }

  // ======================================================================
  // loop-primers
  // ======================================================================

  function bestLoop(seq, lo, hi, name, strand, st, cache) {
    if (cache) {
      var key = lo + ':' + hi + ':' + name + ':' + strand;
      if (!cache.has(key)) {
        cache.set(key, bestLoop(seq, lo, hi, name, strand, st, null));
      }
      return cache.get(key);
    }
    if (hi - lo < st.len_loop[0]) return null;
    var cands = candidates(seq, name, strand, st.len_loop, st.tm_loop, st, lo, hi);
    if (cands.length) {
      cands.sort(function (a, b) { return a.penalty - b.penalty; });
      return cands[0];
    }
    var relaxed = Object.assign({}, st, {
      gc: [25.0, 75.0], dg_end_max: -2.0, max_homopolymer: 5
    });
    cands = candidates(seq, name, strand, st.len_loop, st.tm_loop_relaxed,
                       relaxed, lo, hi);
    if (!cands.length) return null;
    cands.sort(function (a, b) { return a.penalty - b.penalty; });
    var best = cands[0];
    best.relaxed = true;
    best.penalty = rnd(best.penalty + 1.0, 3);
    return best;
  }

  // ======================================================================
  // complete set
  // ======================================================================

  function mkSet(f3, f2, f1, b1, b2, b3, lf, lb, penalty) {
    return {
      f3: f3, f2: f2, f1: f1, b1: b1, b2: b2, b3: b3, lf: lf, lb: lb,
      penalty: penalty, crispr: [], crispr_best: null,
      fip: f1.seq + f2.seq,
      bip: b1.seq + b2.seq,
      amplicon: [f3.start, b3.end],
      core: [f1.end, b1.start],
      loop_f_region: [f2.end, f1.start],
      loop_b_region: [b1.end, b2.start]
    };
  }

  function setOligos(s) {
    var out = [s.f3, s.f2, s.f1, s.b1, s.b2, s.b3];
    if (s.lf) out.push(s.lf);
    if (s.lb) out.push(s.lb);
    return out;
  }

  function design(seq, st) {
    st = withSaltWindows(st || lampDefaults());
    seq = seq.toUpperCase();
    var loopCache = new Map();
    var fHalf = buildFHalf(seq, st);
    var bHalf = buildBHalf(seq, st);
    if (!fHalf.size || !bHalf.size) return [];

    var aLo = st.amplicon[0], aHi = st.amplicon[1];
    var cLo = st.core[0], cHi = st.core[1];
    var sets = [];

    bHalf.forEach(function (bList, e2b) {
      for (var s2f = e2b - aHi; s2f <= e2b - aLo; s2f++) {
        var fList = fHalf.get(s2f);
        if (!fList || !fList.length) continue;
        for (var i = 0; i < bList.length; i++) {
          var b = bList[i];
          for (var j = 0; j < fList.length; j++) {
            var f = fList[j];
            var coreLen = b.inner.start - f.inner.end;
            if (!(cLo <= coreLen && coreLen <= cHi)) continue;
            if (b.outer.end - f.outer.start > st.max_f3_b3) continue;
            if (st.loop_room_any) {
              // minstens een van beide loops moet groot genoeg zijn
              var roomF = f.inner.start - f.mid.end;
              var roomB = b.mid.start - b.inner.end;
              if (Math.max(roomF, roomB) < st.loop_room_any) continue;
            }
            var lf = bestLoop(seq, f.mid.end, f.inner.start, 'LF', '-',
                              st, loopCache);
            var lb = bestLoop(seq, b.inner.end, b.mid.start, 'LB', '+',
                              st, loopCache);
            /* De loop-primers tellen mee met hun eigen kwaliteit en met hun
             * plek in de ladder. Dat ontbrak: een LB onder zijn B2 kostte
             * niets, terwijl maar 7% van de gepubliceerde sets dat doet. */
            var lusPen = 0;
            if (lf) {
              lusPen += lf.penalty
                + bandOf(st.band_tm_gap_lf, lf.tm - f.mid.tm, st.w_tm_gap);
            }
            if (lb) {
              lusPen += lb.penalty
                + bandOf(st.band_tm_gap_lb, lb.tm - b.mid.tm, st.w_tm_gap);
            }
            // Symmetrie tussen de twee helften: hier pas bekend.
            var sym = bandOf(st.band_tm_sym_inner,
                             Math.abs(f.inner.tm - b.inner.tm), st.w_tm_sym)
                    + bandOf(st.band_tm_sym_mid,
                             Math.abs(f.mid.tm - b.mid.tm), st.w_tm_sym)
                    + bandOf(st.band_tm_sym_outer,
                             Math.abs(f.outer.tm - b.outer.tm), st.w_tm_sym);
            if (lf && lb) {
              sym += bandOf(st.band_tm_sym_loop, Math.abs(lf.tm - lb.tm),
                            st.w_tm_sym);
            }
            var pen = f.penalty + b.penalty + lusPen + sym
                      + bandOf(st.band_amplicon, b.mid.end - f.mid.start,
                               st.w_amplicon)
                      + bandOf(st.band_f3b3, b.outer.end - f.outer.start,
                               st.w_f3b3)
                      + bandOf(st.band_core, coreLen, st.w_core);
            var nLoops = (lf !== null ? 1 : 0) + (lb !== null ? 1 : 0);
            if (nLoops < st.want_loops) {
              pen += st.loop_penalty * (st.want_loops - nLoops);
            }
            sets.push(mkSet(f.outer, f.mid, f.inner, b.inner, b.mid, b.outer,
                            lf, lb, rnd(pen, 3)));
          }
        }
      }
    });

    // Hier alleen bijna-identieke sets weggooien, via een raster zodat het
    // lineair blijft. Streng uitdunnen gebeurt pas na de crRNA-stap: een set
    // die hier zou wegvallen kan daar alsnog de beste blijken.
    sets.sort(function (a, b) { return a.penalty - b.penalty; });
    return dedupeGrid(sets, st.dedupe_grid, st.max_sets);
  }

  function anchorsOf(s) {
    return [s.f3.start, s.f2.start, s.f1.end, s.b1.start, s.b2.end, s.b3.end];
  }

  /* Houd per rastervak de best scorende set over; lineair in het aantal. */
  function dedupeGrid(sets, bucket, limit) {
    var seen = new Set();
    var out = [];
    for (var i = 0; i < sets.length; i++) {
      var key = anchorsOf(sets[i]).map(function (a) {
        return Math.floor(a / bucket);
      }).join(',');
      if (seen.has(key)) continue;
      seen.add(key);
      out.push(sets[i]);
      if (out.length >= limit) break;
    }
    return out;
  }

  var VENSTER_VAN = { outer: 'tm_outer', mid: 'tm_mid',
                      inner: 'tm_inner', loop: 'tm_loop' };

  function oligoTerms(o, rol, st) {
    /* Een loop-primer uit het noodvenster is met dat ruimere venster
     * gescoord, dus dan is dat ook de maatstaf voor de verschuiving. */
    var venster = (rol === 'loop' && o.relaxed)
      ? st.tm_loop_relaxed : st[VENSTER_VAN[rol]];
    var midIjk = (IJK_VENSTER[rol][0] + IJK_VENSTER[rol][1]) / 2;
    var verschuif = (venster[0] + venster[1]) / 2 + (st.tm_opt_shift || 0) - midIjk;
    var b = st['band_tm_' + rol];
    var uit = {
      Tm: bandPen(o.tm, b[0] + verschuif, b[1] + verschuif,
                  b[2] + verschuif, b[3] + verschuif, st.w_tm),
      lengte: bandOf(st['band_len_' + rol], o.end - o.start, st.w_len),
      GC: bandOf(st.band_gc, o.gc, st.w_gc)
    };
    uit.eindstabiliteit = (rol === 'inner')
      ? bandOf(st.band_dg5, dgEnd(o.seq, st.dg_end_len, false, st.dg_temp),
               st.w_dg_end)
      : bandOf(st.band_dg3, o.dg3, st.w_dg_end);
    if (rol !== 'inner') {
      var over = gcRun3p(o.seq) - st.gc_run_3p_max;
      if (over > 0) uit["G/C-reeks aan het 3'-eind"] = over * st.gc_run_3p_penalty;
    }
    var sc = maxSelfComplement(o.seq, 5);
    if (sc) uit.zelfcomplement = (sc - 4) * 0.8;
    return uit;
  }

  /* Waar de LAMP-score van een set vandaan komt, term voor term. Opnieuw
   * uitgerekend in plaats van onthouden, zodat de uitsplitsing niet uit de
   * pas kan lopen met de zoeker; de som hoort gelijk te zijn aan s.penalty.
   * LF en LB staan er bewust niet bij: hun kwaliteit telt niet mee in de
   * score, alleen of ze er zijn. */
  function scoreTerms(s, st) {
    st = withSaltWindows(st);
    var uit = {};
    function tel(waar, hoeveel) {
      // zelfde afronding per optelling als de Python-kant, anders loopt de
      // uitsplitsing op de derde decimaal uiteen
      if (hoeveel) uit[waar] = rnd((uit[waar] || 0) + hoeveel, 6);
    }
    var paren = [[s.f3, 'outer'], [s.b3, 'outer'], [s.f2, 'mid'],
                 [s.b2, 'mid'], [s.f1, 'inner'], [s.b1, 'inner']];
    if (s.lf) paren.push([s.lf, 'loop']);
    if (s.lb) paren.push([s.lb, 'loop']);
    paren.forEach(function (pr) {
      var t = oligoTerms(pr[0], pr[1], st);
      Object.keys(t).forEach(function (k) { tel(k + ' van de primers', t[k]); });
      if (pr[0].relaxed) tel('loop-primer uit het noodvenster', 1.0);
    });
    tel('gat F3->F2 en B2->B3',
        bandOf(st.band_gap_f, s.f2.start - s.f3.end, st.w_gap)
        + bandOf(st.band_gap_b, s.b3.start - s.b2.end, st.w_gap));
    tel('Tm-verschil tussen voor- en achterkant',
        bandOf(st.band_tm_sym_inner, Math.abs(s.f1.tm - s.b1.tm), st.w_tm_sym)
        + bandOf(st.band_tm_sym_mid, Math.abs(s.f2.tm - s.b2.tm), st.w_tm_sym)
        + bandOf(st.band_tm_sym_outer, Math.abs(s.f3.tm - s.b3.tm), st.w_tm_sym)
        + ((s.lf && s.lb)
           ? bandOf(st.band_tm_sym_loop, Math.abs(s.lf.tm - s.lb.tm), st.w_tm_sym)
           : 0));
    tel('Tm-ladder binnen de set',
        bandOf(st.band_tm_gap_f, s.f1.tm - s.f2.tm, st.w_tm_gap)
        + bandOf(st.band_tm_gap_b, s.b1.tm - s.b2.tm, st.w_tm_gap)
        + bandOf(st.band_tm_gap_of, s.f1.tm - s.f3.tm, st.w_tm_gap)
        + bandOf(st.band_tm_gap_ob, s.b1.tm - s.b3.tm, st.w_tm_gap)
        + (s.lf ? bandOf(st.band_tm_gap_lf, s.lf.tm - s.f2.tm, st.w_tm_gap) : 0)
        + (s.lb ? bandOf(st.band_tm_gap_lb, s.lb.tm - s.b2.tm, st.w_tm_gap) : 0));
    tel('F2->F1c afstand',
        bandOf(st.band_f2f1_f, s.f1.start - s.f2.start, st.w_f2f1)
        + bandOf(st.band_f2f1_b, s.b2.end - s.b1.end, st.w_f2f1));
    tel('ruimte voor de loop-primers',
        bandOf(st.band_loop_room, s.f1.start - s.f2.end, st.w_loop_room)
        + bandOf(st.band_loop_room, s.b2.start - s.b1.end, st.w_loop_room));
    tel('amplicon F2-B2',
        bandOf(st.band_amplicon, s.b2.end - s.f2.start, st.w_amplicon));
    tel('F3-B3 lengte',
        bandOf(st.band_f3b3, s.b3.end - s.f3.start, st.w_f3b3));
    tel('core F1c-B1c', bandOf(st.band_core, s.core[1] - s.core[0], st.w_core));
    var nLoops = (s.lf ? 1 : 0) + (s.lb ? 1 : 0);
    if (nLoops < st.want_loops) {
      tel('ontbrekende loop-primer', st.loop_penalty * (st.want_loops - nLoops));
    }
    var d = s.duplex;
    if (d) {
      tel('dimeren', bandOf(st.band_dimer, d.dimer_dg, st.w_dimer)
          + bandOf(st.band_dimer_load, d.dimer_last || 0, st.w_dimer_load)
          + bandOf(st.band_dimer_count, d.n_dimers || 0, st.w_dimer_count));
      tel('haarspelden', bandOf(st.band_hairpin, d.hairpin_dg, st.w_hairpin)
          + bandOf(st.band_hairpin_count, d.n_hairpins || 0, st.w_hairpin_count));
      tel("haarspeld aan een 3'-eind",
          bandOf(st.band_hairpin_3p, d.hairpin_3p_dg || 0, st.w_hairpin_3p));
    }
    var net = {};
    Object.keys(uit).forEach(function (k) {
      var v = rnd(uit[k], 3);
      if (v) net[k] = v;
    });
    return net;
  }

  /* Kies `limit` sets die elk een eigen keuze zijn. minSeparation op 0 (de
   * standaard) laat de beste regio de lijst vullen; `key` bepaalt wat een set
   * tot een eigen keuze maakt - de pijplijn geeft daar het gekozen crRNA mee,
   * want drie sets die 3 nt uit elkaar liggen en hetzelfde crRNA aanbieden
   * zijn geen drie keuzes. Blijven er te weinig over, dan wordt aangevuld met
   * de best scorende rest. */
  function diversify(sets, limit, minSeparation, key) {
    minSeparation = minSeparation === undefined ? 0 : minSeparation;
    var kept = [], rest = [], gezien = new Set();
    for (var i = 0; i < sets.length; i++) {
      if (minSeparation) {
        var dichtbij = false;
        for (var k = 0; k < kept.length; k++) {
          if (Math.abs(sets[i].f2.start - kept[k].f2.start) < minSeparation) {
            dichtbij = true;
            break;
          }
        }
        if (dichtbij) continue;
      }
      if (key) {
        var sl = key(sets[i]);
        if (gezien.has(sl)) { rest.push(sets[i]); continue; }
        gezien.add(sl);
      }
      kept.push(sets[i]);
      if (kept.length >= limit) return kept;
    }
    for (var r = 0; r < rest.length && kept.length < limit; r++) {
      kept.push(rest[r]);
    }
    kept.sort(function (a, b) { return a.penalty - b.penalty; });
    return kept;
  }

  /* Welk crRNA biedt deze set aan? Twee sets met hetzelfde zijn een keuze. */
  var _geenTeller = 0;
  function crrnaKey(s) {
    var c = s.crispr_best;
    if (!c) return 'geen:' + (++_geenTeller);
    return c.start + ':' + c.end + ':' + c.strand;
  }

  // ======================================================================
  // crispr
  // ======================================================================

  var IUPAC = {
    A: 'A', C: 'C', G: 'G', T: 'T', U: 'T',
    R: 'AG', Y: 'CT', S: 'CG', W: 'AT', K: 'GT', M: 'AC',
    B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT'
  };

  // crRNA direct repeats (het stemloop-deel, 5' van de spacer).
  var SC_LB = 'UAAUUUCUACUAAGUGUAGAU';   // LbCas12a, 21 nt
  var SC_AS = 'UAAUUUCUACUCUUGUAGAU';    // AsCas12a, 20 nt

  /* Cas12b-sgRNA scaffold (AacCas12b-gebaseerd), 91 nt; de spacer komt er 3'
   * achter. Letterlijk uit Joung et al., STOPCovid, Materials and Methods:
   * "AapCas12b Guide RNA targeting SARS-CoV-2 N gene" - PMC7273289. */
  var SC_AAC = 'GUCUAGAGGACAGAAUUUUUCAACGGGUGUGCCAAUGGCCACUUUCCAGGUGGCAAAGCC'
             + 'CGUUGAGCUUCUCAAAUCUGAGAAGUGGCAC';

  /* Welke presets het keuzemenu toont, in deze volgorde. */
  var UI_ENZYMES = ['aapcas12b', 'aaccas12b', 'bthcas12b', 'lbcas12a', 'ascas12a'];

  /* Enzympresets. tempMax = hoogste temperatuur waarbij het enzym nog actief
   * is; null betekent: niet thermostabiel, dus geen one-pot met LAMP. */
  var ENZYMES = {
    'cas12a-nttn': {
      pam: 'NTTN', side: 5, spacer: [20, 23], scaffold: SC_LB,
      pamPrefer: 'TTTV', scaffoldIsRepeat: true,
      label: 'Cas12a, ruime PAM (NTTN)', tempMax: null,
      note: 'Ruime PAM-variant (o.a. enAsCas12a). Cas12a is niet thermostabiel: gebruik een twee-staps protocol (eerst LAMP, daarna de Cas-reactie bij 37 C).'
    },
    'cas12a-tttv': {
      pam: 'TTTV', side: 5, spacer: [20, 23], scaffold: SC_LB,
      pamPrefer: null, scaffoldIsRepeat: true,
      label: 'Cas12a, strikte PAM (TTTV)', tempMax: null,
      note: 'Klassieke Cas12a-PAM. Niet thermostabiel: twee-staps protocol.'
    },
    'lbcas12a': {
      pam: 'TTTV', side: 5, spacer: [20, 23], scaffold: SC_LB,
      pamPrefer: null, scaffoldIsRepeat: true,
      label: 'LbCas12a (TTTV)', tempMax: null,
      note: 'Lachnospiraceae bacterium ND2006. Niet thermostabiel: twee-staps protocol.'
    },
    'ascas12a': {
      pam: 'TTTV', side: 5, spacer: [20, 23], scaffold: SC_AS,
      pamPrefer: null, scaffoldIsRepeat: true,
      label: 'AsCas12a (TTTV)', tempMax: null,
      note: 'Acidaminococcus sp. BV3L6. Niet thermostabiel: twee-staps protocol.'
    },
    'aapcas12b': {
      pam: 'TTN', side: 5, spacer: [20, 20], scaffold: SC_AAC,
      /* ATTN is de gepubliceerde PAM van de zusterorthologen BthCas12b en
       * BhCas12b v4; voor deze twee is TTN het gepubliceerde motief. Daarom
       * voorkeur, geen filter. Het scaffold is hier een sgRNA van 91 nt en
       * geen Cas12a-achtige direct repeat, dus seed-paring wordt gestraft. */
      pamPrefer: 'ATTN', scaffoldIsRepeat: false,
      label: 'AapCas12b - Alicyclobacillus acidiphilus (TTN)', tempMax: 60,
      note: 'Thermostabiel, gebruikt in STOPCovid voor one-pot RT-LAMP. Activiteit valt weg boven ~60 C. sgRNA van 111 nt: 91 nt scaffold + 20 nt spacer, zoals gepubliceerd in STOPCovid.'
    },
    'aaccas12b': {
      pam: 'TTN', side: 5, spacer: [20, 20], scaffold: SC_AAC,
      /* ATTN is de gepubliceerde PAM van de zusterorthologen BthCas12b en
       * BhCas12b v4; voor deze twee is TTN het gepubliceerde motief. Daarom
       * voorkeur, geen filter. Het scaffold is hier een sgRNA van 91 nt en
       * geen Cas12a-achtige direct repeat, dus seed-paring wordt gestraft. */
      pamPrefer: 'ATTN', scaffoldIsRepeat: false,
      label: 'AacCas12b - Alicyclobacillus acidoterrestris (TTN)', tempMax: 60,
      note: 'Thermostabiel. Activiteit valt weg boven ~60 C. Het scaffold hier is het AacCas12b-scaffold uit STOPCovid; controleer het tegen het protocol van je leverancier.'
    },
    'bthcas12b': {
      pam: 'ATTN', side: 5, spacer: [19, 20], scaffold: null,
      pamPrefer: null, scaffoldIsRepeat: false,
      label: 'BthCas12b - Bacillus thermoamylovorans (ATTN)', tempMax: 60,
      note: 'Strakkere PAM (ATTN). De verwerkte crRNA-spacer is 19 nt; 20 nt wordt ook gebruikt. Het sgRNA-scaffold staat alleen in de supplementaire data van Teng et al. (2019) en is hier niet ingevuld: plak het zelf in het scaffold-veld.'
    },
    'spcas9': {
      pam: 'NGG', side: 3, spacer: [20, 20], scaffold: null,
      pamPrefer: null, scaffoldIsRepeat: false,
      label: 'SpCas9 (NGG)', tempMax: null,
      note: "PAM ligt 3' van de protospacer. Niet thermostabiel: twee-staps protocol."
    }
  };

  /* Watson-Crick-paren voor RNA. Zie rna_pairing in lampcrispr/crispr.py. */
  var RNA_PAAR = { A: 'U', U: 'A', G: 'C', C: 'G' };
  var FLANK5 = 2;

  /* Langste aaneengesloten Watson-Crick-paring tussen spacer en other; geeft
   * [langste paring overal, langste paring die de seed raakt]. Cas12a heeft de
   * pseudoknoop van zijn direct repeat nodig, en elk stuk RNA dat daarmee kan
   * paren verstoort dat - de spacer zelf inbegrepen (Creutzburg et al., NAR
   * 2020). */
  function rnaPairing(spacer, other, seedLen) {
    if (!other) return [0, 0];
    seedLen = seedLen === undefined ? 6 : seedLen;
    var beste = 0, besteSeed = 0;
    for (var i = 0; i < spacer.length; i++) {
      for (var j = 0; j < other.length; j++) {
        var k = 0;
        while (i + k < spacer.length && j - k >= 0
               && RNA_PAAR[spacer[i + k]] === other[j - k]) k++;
        if (k > beste) beste = k;
        if (k && i < seedLen && k > besteSeed) besteSeed = k;
      }
    }
    return [beste, besteSeed];
  }

  function crisprDefaults() {
    return {
      pam: 'NTTN', pam_side: 5, spacer_len: [20, 23],
      gc: [25.0, 70.0], max_homopolymer: 4,
      scaffold: 'AAUUUCUACUAAGUGUAGAU',
      /* Voorkeurs-PAM als IUPAC-motief, uitgelijnd op het 3'-eind van de PAM
       * en desnoods langer dan pam zelf (dan wordt flank5 meegelezen). Alleen
       * zinvol waar het filter ruimer is dan de voorkeur. */
      pam_prefer: null, pam_prefer_bonus: 1.0,
      /* Is scaffold een Cas12a-achtige direct repeat of een lang Cas12b-sgRNA?
       * Alleen bij een direct repeat wordt paring met de seed afgekeurd. */
      scaffold_is_repeat: true, seed_len: 6,
      scaffold_seed_pair_max: 4, scaffold_pair_from: 5,
      scaffold_pair_penalty: 0.6,
      /* Hoeveel bruikbare crRNA-plekken een set minstens moet opleveren. Een
       * set met maar een plek is kwetsbaar: werkt dat ene crRNA nat niet, dan
       * is de hele set onbruikbaar. Hoger zetten laat de zoeker sets kiezen
       * waar meer PAM-posities in passen - bij een core-plaatsing groeit de
       * core daarvoor zo nodig. */
      min_sites: 1
    };
  }

  function crisprForEnzyme(name) {
    var e = ENZYMES[String(name).toLowerCase()];
    if (!e) throw new Error('onbekend enzym: ' + name);
    var st = crisprDefaults();
    st.pam = e.pam;
    st.pam_side = e.side;
    st.spacer_len = [e.spacer[0], e.spacer[1]];
    st.scaffold = e.scaffold;
    st.pam_prefer = e.pamPrefer === undefined ? null : e.pamPrefer;
    st.scaffold_is_repeat = e.scaffoldIsRepeat === undefined
      ? true : e.scaffoldIsRepeat;
    return st;
  }

  function matchPam(seq, motif) {
    if (seq.length !== motif.length) return false;
    for (var i = 0; i < motif.length; i++) {
      var allowed = IUPAC[motif[i]];
      if (!allowed || allowed.indexOf(seq[i]) === -1) return false;
    }
    return true;
  }

  function mkSite(strand, start, end, pam, proto, gc, flank5, par, parSeed) {
    return {
      strand: strand, start: start, end: end, pam: pam, protospacer: proto,
      spacer_rna: proto.replace(/T/g, 'U'), gc: gc,
      region: '', conflict: '', score: 0, note: '',
      flank5: flank5 || '', scaffold_pair: par || 0,
      scaffold_pair_seed: parSeed || 0
    };
  }

  function scanStrand(seq, strand, offsetMap, st) {
    var out = [];
    var plen = st.pam.length;
    for (var slen = st.spacer_len[0]; slen <= st.spacer_len[1]; slen++) {
      var total = plen + slen;
      for (var i = 0; i + total <= seq.length; i++) {
        var block = seq.substr(i, total);
        if (block.indexOf('N') !== -1) continue;
        var pam, proto;
        if (st.pam_side === 5) {
          pam = block.slice(0, plen); proto = block.slice(plen);
        } else {
          proto = block.slice(0, slen); pam = block.slice(slen);
        }
        if (!matchPam(pam, st.pam)) continue;
        var gc = gcPercent(proto);
        if (!(st.gc[0] <= gc && gc <= st.gc[1])) continue;
        if (maxHomopolymer(proto) > st.max_homopolymer) continue;
        var spacerRna = proto.replace(/T/g, 'U');
        /* Paring tussen spacer en scaffold. Bij een Cas12a-achtige direct
         * repeat is paring met de seed vrijwel dodelijk, dus die kandidaten
         * vallen af; bij een lang sgRNA wordt alleen gestraft. */
        var par = 0, parSeed = 0;
        if (st.scaffold) {
          var pr = rnaPairing(spacerRna, st.scaffold, st.seed_len);
          par = pr[0]; parSeed = pr[1];
          if (st.scaffold_is_repeat && parSeed > st.scaffold_seed_pair_max) {
            continue;
          }
        }
        var flank = st.pam_side === 5
          ? seq.slice(Math.max(0, i - FLANK5), i) : '';
        var ab = offsetMap(i, i + total);
        out.push(mkSite(strand, ab[0], ab[1], pam, proto, rnd(gc, 1),
                        flank, par, parSeed));
      }
    }
    return out;
  }

  /* Past de PAM, met zijn 5'-context, op het voorkeursmotief? Te weinig
   * context bewaard -> nee, liever geen bonus dan een bonus op een gok. */
  function pamMatchesPrefer(s, st) {
    var motief = st.pam_prefer;
    if (!motief || st.pam_side !== 5) return false;
    var heel = (s.flank5 || '') + s.pam;
    if (heel.length < motief.length) return false;
    return matchPam(heel.slice(heel.length - motief.length), motief);
  }

  function scoreSite(s, st) {
    var sc = 10.0;
    sc -= Math.abs(s.gc - 50.0) * 0.06;
    /* PAM-voorkeur. Hier stonden eerder een bonus voor "PAM begint met T" en
     * een bonus voor een V op positie 4. Bij een filter van TTTV zijn die
     * allebei per definitie waar: 2,0 punt bij elke kandidaat, die niets
     * rangschikte. Bij een filter van TTN gold de eerste alleen voor PAM =
     * TTT, dus werd daar een voorkeur beloond die geen bron noemt. */
    if (pamMatchesPrefer(s, st)) sc += (st.pam_prefer_bonus || 0);
    if (s.protospacer[0] === 'T') sc += 0.2;
    if (s.protospacer.indexOf('TTTT') !== -1) sc -= 1.0;
    sc -= Math.max(0, maxHomopolymer(s.protospacer) - 3) * 0.4;
    var ergste = Math.max(s.scaffold_pair_seed || 0, s.scaffold_pair || 0);
    if (ergste >= st.scaffold_pair_from) {
      sc -= (ergste - st.scaffold_pair_from + 1) * st.scaffold_pair_penalty;
    }
    return sc;
  }

  function dedupeSites(sites) {
    var seen = new Set();
    var out = [];
    for (var i = 0; i < sites.length; i++) {
      var s = sites[i];
      var anchor = s.strand === '+' ? s.start : s.end;
      var key = s.strand + ':' + anchor;
      if (seen.has(key)) continue;
      seen.add(key);
      out.push(s);
    }
    return out;
  }

  function findSites(seq, st, lo, hi) {
    st = st || crisprDefaults();
    seq = seq.toUpperCase();
    lo = lo === undefined ? 0 : lo;
    hi = hi === undefined ? seq.length : hi;
    /* Het venster wordt met FLANK5 verbreed zodat de 5'-context van een PAM
     * op de regiogrens niet wegvalt; kandidaten die daardoor buiten [lo, hi)
     * vallen worden hieronder weggefilterd. */
    var wLo = Math.max(0, lo - FLANK5);
    var wHi = Math.min(seq.length, hi + FLANK5);
    var window = seq.slice(wLo, wHi);
    var n = window.length;

    var plus = scanStrand(window, '+', function (a, b) {
      return [wLo + a, wLo + b];
    }, st);
    var rc = revcomp(window);
    var minus = scanStrand(rc, '-', function (a, b) {
      return [wLo + n - b, wLo + n - a];
    }, st);

    var sites = plus.concat(minus).filter(function (x) {
      return lo <= x.start && x.end <= hi;
    });
    for (var i = 0; i < sites.length; i++) {
      sites[i].score = rnd(scoreSite(sites[i], st), 3);
    }
    sites.sort(function (a, b) { return b.score - a.score; });
    return dedupeSites(sites);
  }

  /* allowCore / allowLoops bepalen welke regio's meedoen. Een plek in een
   * loop-regio botst alleen echt met de loop-primer als ze elkaar overlappen;
   * ligt het crRNA ernaast, dan kunnen beide en blijft de primer staan. */
  function annotateForLampSet(seq, lampSet, st, allowLoops, allowCore) {
    st = st || crisprDefaults();
    allowLoops = allowLoops !== false;
    allowCore = allowCore !== false;
    var results = [];
    var i, s;

    if (allowCore) {
      var core = findSites(seq, st, lampSet.core[0], lampSet.core[1]);
      for (i = 0; i < core.length; i++) {
        s = core[i];
        s.region = 'core';
        s.conflict = '';
        s.note = 'tussen F1c en B1c; LF en LB blijven beide bruikbaar';
        results.push(s);
      }
    }

    if (allowLoops) {
      var fl = findSites(seq, st, lampSet.loop_f_region[0],
                         lampSet.loop_f_region[1]);
      for (i = 0; i < fl.length; i++) {
        s = fl[i];
        s.region = 'loopF';
        results.push(s);
      }
      var bl = findSites(seq, st, lampSet.loop_b_region[0],
                         lampSet.loop_b_region[1]);
      for (i = 0; i < bl.length; i++) {
        s = bl[i];
        s.region = 'loopB';
        results.push(s);
      }
    }

    // Een loop-plek botst alleen met de loop-primer als ze overlappen.
    var kept = [];
    for (i = 0; i < results.length; i++) {
      s = results[i];
      if (s.region === 'loopF' || s.region === 'loopB') {
        var prim = s.region === 'loopF' ? lampSet.lf : lampSet.lb;
        var naam = s.region === 'loopF' ? 'LF' : 'LB';
        if (prim === null) {
          s.conflict = '';
          s.note = s.region + '-regio; er is geen ' + naam + '-primer';
        } else if (s.start < prim.end && prim.start < s.end) {
          s.conflict = naam;
          s.score -= 1.0;
          s.note = 'overlapt de ' + naam + '-primer; die moet je weglaten';
        } else {
          s.conflict = '';
          s.note = 'in de ' + s.region + '-regio naast de ' + naam +
            '-primer; beide blijven bruikbaar';
        }
      }
      s.score = rnd(s.score, 3);
      kept.push(s);
    }

    kept.sort(function (a, b) { return b.score - a.score; });
    return kept;
  }

  // ======================================================================
  // pipeline
  // ======================================================================

  /* Kleinste core waarin PAM + protospacer nog past: met de kortste spacer,
   * niet de langste. Een spacer van 20 nt past in 26 nt, en die drie nt tellen
   * mee omdat de core in de dumbbell-steel terechtkomt. Gepubliceerde sets
   * houden daar mediaan 8 nt en maximaal 32, dus ook 26 is al de bovenkant
   * van de praktijk. */
  function effectiveCoreMin(crSt) {
    return crSt.pam.length + crSt.spacer_len[0] + 2;
  }

  var PLACEMENTS = {
    'core': 'crRNA in de core; de core wordt groot genoeg gemaakt voor PAM+spacer. LF en LB blijven allebei bruikbaar, maar het amplicon wordt er groter van.',
    'loop-replace': 'crRNA in een loop-regio, over de loop-primer heen. Die ene primer laat je weg; de core hoeft niet te groeien, dus dit geeft het kortste amplicon.'
  };
  /* Vervallen: 'loop-keep', crRNA naast de loop-primer met beide primers
   * erin. Om ze naast elkaar te laten passen moest de loop naar 75-83 nt van
   * 5'-eind tot 5'-eind, ruim boven de 40-60 nt van Eiken en boven de p95 van
   * 60 in 41 gepubliceerde sets, en het leverde daarbij de minste
   * crRNA-plekken van de drie. */

  /* Pas de afstandseisen aan zodat het crRNA er ook echt in past. */
  /* Het F2-F1c venster wordt hier niet meer opgerekt voor de loop-primers: op
   * de gepubliceerde waarden (55-90 nt) blijft er vanzelf 20-45 nt loop-ruimte
   * over. Oprekken zou een venster dat iemand zelf krapper zet stil overrulen. */
  function constrain(lampSt, crSt, placement) {
    var need = effectiveCoreMin(crSt);
    if (placement === 'core') {
      if (lampSt.core[0] < need) {
        lampSt = Object.assign({}, lampSt, {
          core: [need, Math.max(lampSt.core[1], need + 30)]
        });
      }
      return lampSt;
    }
    /* Loop-plaatsing: hier wordt het LAMP-ontwerp niet aangepast. Een
     * eerdere versie eiste dat een van beide lussen minstens PAM+spacer groot
     * was (loop_room_any). Gemeten over 1500 kandidaten leverde die eis 76%
     * en 88% sets met een crRNA-plek op, tegen 73% en 83% zonder - drie tot
     * vijf procentpunt, en daarvoor week het ontwerp af van standaard LAMP.
     * Dat is de ruil niet waard. */
    return lampSt;
  }

  function widen(w, d) { return [w[0] - d, w[1] + d]; }

  /* De standaardinstellingen laten primers tot 25 nt toe (loops tot 26), dus
   * de verruiming begint daarboven. De lengtevloer van 18 nt zakt pas in de
   * laatste stappen, want daaronder wordt een primer op een humane
   * achtergrond slecht specifiek; liever dan helemaal geen set. */
  var RELAX_STAGES = [
    ['strikt', null],
    ['primers tot 28 nt',
     { len_f3: [18, 28], len_f2: [18, 28], len_f1: [18, 28],
       len_loop: [17, 28] }],
    ["Tm-vensters +/-2 C, GC 25-75%, primers tot 30 nt, ruimer amplicon",
     { gc: [25.0, 75.0], len_f3: [17, 30], len_f2: [17, 30],
       len_f1: [17, 30], len_loop: [16, 30], f2_to_f1: [38, 72],
       amplicon: [110, 220], tm_outer: null, tm_mid: null, tm_inner: null }],
    ["loop-primers niet vereist, soepeler 3'-eind",
     { gc: [25.0, 75.0], len_f3: [17, 30], len_f2: [17, 30],
       len_f1: [17, 30], len_loop: [16, 30], f2_to_f1: [38, 72],
       amplicon: [110, 220], tm_outer: null, tm_mid: null, tm_inner: null,
       want_loops: 0, dg_end_max: -2.5, max_homopolymer: 5 }]
  ];

  function applyStage(base, over) {
    var kw = Object.assign({}, over);
    ['tm_outer', 'tm_mid', 'tm_inner'].forEach(function (f) {
      if (f in kw && kw[f] === null) kw[f] = widen(base[f], 2.0);
    });
    return Object.assign({}, base, kw);
  }

  function runWithNotes(seq, opts) {
    opts = opts || {};
    var base = opts.lamp || lampDefaults();
    var crSt = opts.crispr || crisprDefaults();
    var top = opts.top === undefined ? 5 : opts.top;
    var requireCrrna = opts.requireCrrna !== false;
    var placement = opts.placement || 'core';
    if (!PLACEMENTS[placement]) throw new Error('onbekende plaatsing: ' + placement);
    var autoRelax = opts.autoRelax !== false;

    var stages = autoRelax ? RELAX_STAGES : RELAX_STAGES.slice(0, 1);
    var notes = [];
    var wens = Math.max(1, crSt.min_sites || 1);
    for (var i = 0; i < stages.length; i++) {
      var label = stages[i][0], over = stages[i][1];
      var st = over ? applyStage(base, over) : base;
      var r = runOnce(seq, st, crSt, top, requireCrrna, placement);
      if (!r.sets.length) continue;
      if (over) notes.push('eisen verruimd om iets te vinden: ' + label);
      /* Binnen een stap zakt runOnce zelf terug op het hoogste aantal
       * crRNA-plekken dat haalbaar is: minder keuze inleveren is een kleinere
       * concessie dan de Tm- en GC-vensters loslaten. */
      if (requireCrrna && r.gehaald < wens) {
        notes.push('niet meer dan ' + r.gehaald + ' crRNA-' +
                   (r.gehaald === 1 ? 'plek' : 'plekken') +
                   ' haalbaar per set, terwijl er ' + wens +
                   ' gevraagd waren');
      }
      return { sets: r.sets, notes: notes, settings: st };
    }
    return { sets: [], notes: notes, settings: base };
  }

  /* Kijk of de oligo's die je bestelt aan elkaar of aan zichzelf plakken.
   * Met FIP en BIP als geheel, want dat is wat er in de buis zit. */
  function checkDuplexes(s, st) {
    var buis = { F3: s.f3.seq, B3: s.b3.seq, FIP: s.fip, BIP: s.bip };
    if (s.lf) buis.LF = s.lf.seq;
    if (s.lb) buis.LB = s.lb.seq;
    var namen = Object.keys(buis);
    var T = st.dg_temp;
    var ergste3p = 0, paar3p = '', last = 0, nParen = 0, nDimeren = 0;
    for (var i = 0; i < namen.length; i++) {
      for (var j = i; j < namen.length; j++) {
        var p3 = dimerDg(buis[namen[i]], buis[namen[j]], undefined, T)[1];
        nParen++;
        if (p3 <= st.dimer_load_drempel) last += p3;
        nDimeren += dimerCount(buis[namen[i]], buis[namen[j]],
                               st.structuur_drempel, T);
        if (p3 < ergste3p) { ergste3p = p3; paar3p = namen[i] + '+' + namen[j]; }
      }
    }
    var ergsteHp = 0, hpNaam = '', ergsteHp3 = 0, hp3Naam = '', nHaar = 0;
    for (var k = 0; k < namen.length; k++) {
      var h = hairpinDg(buis[namen[k]], undefined, T);
      if (h < ergsteHp) { ergsteHp = h; hpNaam = namen[k]; }
      var h3 = hairpin3pDg(buis[namen[k]], undefined, T);
      if (h3 < ergsteHp3) { ergsteHp3 = h3; hp3Naam = namen[k]; }
      nHaar += hairpinCount(buis[namen[k]], st.structuur_drempel, undefined, T);
    }
    return {
      dimer_dg: rnd(ergste3p, 2), dimer_paar: paar3p,
      /* De ergste dimeer alleen zegt weinig: gepubliceerde sets zitten daar
       * mediaan al op -7,5. Wat een set echt onderscheidt is hoeveel paren er
       * samen aan trekken, dus ook de last per paar. */
      dimer_last: nParen ? rnd(last / nParen, 2) : 0.0,
      dimer_paren: nParen,
      hairpin_dg: rnd(ergsteHp, 2), hairpin_oligo: hpNaam,
      hairpin_3p_dg: rnd(ergsteHp3, 2), hairpin_3p_oligo: hp3Naam,
      n_hairpins: nHaar, n_dimers: nDimeren, dg_temp: T,
      dimer_waarschuwing: ergste3p < st.dimer_warn_dg,
      hairpin_waarschuwing: ergsteHp < st.hairpin_warn_dg
    };
  }

  /* Straf voor dimeren en haarspelden, op de geijkte banden. Dit is een
   * onderdeel van de LAMP-score, geen aparte stap achteraf: een set waarvan
   * de oligo's aan elkaar plakken is een slechtere LAMP-set, ook als de Tm's
   * en de afstanden kloppen. */
  function duplexPenalty(d, st) {
    return bandOf(st.band_dimer, d.dimer_dg, st.w_dimer)
         + bandOf(st.band_dimer_load, d.dimer_last, st.w_dimer_load)
         + bandOf(st.band_hairpin, d.hairpin_dg, st.w_hairpin)
         + bandOf(st.band_hairpin_3p, d.hairpin_3p_dg || 0, st.w_hairpin_3p)
         + bandOf(st.band_hairpin_count, d.n_hairpins || 0, st.w_hairpin_count)
         + bandOf(st.band_dimer_count, d.n_dimers || 0, st.w_dimer_count);
  }

  /* Eerst de beste LAMP-sets, daarna pas het crRNA.
   *
   * De volgorde is bewust: de LAMP-reactie moet werken, en een crRNA-plek is
   * een voorwaarde om een set te mogen tonen - geen reden om een mindere set
   * hoger te zetten. Het crRNA filtert dus wel, maar rangschikt niet. Dat was
   * eerder andersom, met gevolgen die je op het target niet zag: de
   * crRNA-bonus bewoog ongeveer 5,5 punt terwijl de hele spreiding in
   * LAMP-kwaliteit over alle kandidaten 0,97 punt was. */
  function runOnce(seq, lampSt, crSt, top, requireCrrna, placement) {
    lampSt = constrain(lampSt, crSt, placement);
    var allowCore = placement === 'core';
    var allowLoops = placement !== 'core';

    // --- 1. LAMP ------------------------------------------------------
    var sets = design(seq, lampSt);
    var gehaald = Math.max(1, crSt.min_sites || 1);
    if (!sets.length) return { sets: [], gehaald: gehaald };

    // --- 2. crRNA-plekken opzoeken en daarop filteren -----------------
    for (var i = 0; i < sets.length; i++) {
      var s = sets[i];
      s.crispr = annotateForLampSet(seq, s, crSt, allowLoops, allowCore);
      s.crispr_best = s.crispr.length ? s.crispr[0] : null;
    }
    var bruikbaar = sets;
    if (requireCrrna) {
      var beschikbaar = 0;
      for (var m = 0; m < sets.length; m++) {
        if (sets[m].crispr.length > beschikbaar) beschikbaar = sets[m].crispr.length;
      }
      gehaald = Math.max(1, Math.min(gehaald, beschikbaar));
      bruikbaar = sets.filter(function (x) {
        return x.crispr.length >= gehaald;
      });
    }
    if (!bruikbaar.length) return { sets: [], gehaald: gehaald };

    // --- 3. De LAMP-score afmaken over de kop van de lijst ------------
    // Dimeren en haarspelden horen bij de LAMP-kwaliteit, maar kosten ~5 ms
    // per set, dus ze gaan alleen over de beste duplex_pool kandidaten.
    var pool = bruikbaar.slice(0, lampSt.duplex_pool);
    for (var q = 0; q < pool.length; q++) {
      var kset = pool[q];
      kset.duplex = checkDuplexes(kset, lampSt);
      kset.penalty = rnd(kset.penalty + duplexPenalty(kset.duplex, lampSt), 3);
    }
    pool.sort(function (a, b) { return a.penalty - b.penalty; });

    // --- 4. Uitdunnen op plek, zodat elke getoonde set een eigen keuze is
    // Uitdunnen op crRNA, niet op plek: de beste regio mag de lijst vullen,
    // maar drie sets met hetzelfde crRNA zijn geen drie keuzes.
    return { sets: diversify(pool, top, lampSt.min_separation,
                             requireCrrna ? crrnaKey : null).slice(0, top),
             gehaald: gehaald };
  }

  // ======================================================================
  // invoer
  // ======================================================================

  /* Leest platte sequentie of FASTA; geeft {name, seq, warnings}. */
  function parseInput(text) {
    var name = '';
    var lines = String(text).split(/\r?\n/);
    var parts = [];
    for (var i = 0; i < lines.length; i++) {
      var ln = lines[i].trim();
      if (!ln) continue;
      if (ln[0] === '>') {
        if (!name) name = ln.slice(1).split(/\s+/)[0] || 'target';
        continue;
      }
      parts.push(ln);
    }
    var raw = parts.join('').toUpperCase().replace(/[\s0-9]/g, '');
    var seq = '';
    var bad = {};
    for (var j = 0; j < raw.length; j++) {
      var c = raw[j];
      if (c === 'U') { seq += 'T'; bad.U = true; continue; }
      if ('ACGTN'.indexOf(c) !== -1) { seq += c; continue; }
      if (IUPAC[c]) { seq += 'N'; bad[c] = true; continue; }
      bad[c] = true;
    }
    var warnings = [];
    if (bad.U) warnings.push('U gelezen als T (RNA-invoer)');
    var degen = Object.keys(bad).filter(function (c) {
      return c !== 'U' && IUPAC[c];
    }).sort();
    var weg = Object.keys(bad).filter(function (c) {
      return c !== 'U' && !IUPAC[c];
    }).sort();
    if (degen.length) {
      warnings.push('degeneratiecodes als N gelezen: ' + degen.join(' '));
    }
    if (weg.length) {
      warnings.push('onverwachte tekens weggelaten: ' + weg.join(' '));
    }
    return { name: name || 'target', seq: seq, warnings: warnings };
  }

  var api = {
    version: '0.1.0',
    revcomp: revcomp, tm: tm, gcPercent: gcPercent, dgEnd: dgEnd,
    maxHomopolymer: maxHomopolymer, maxSelfComplement: maxSelfComplement,
    lampDefaults: lampDefaults, crisprDefaults: crisprDefaults,
    crisprForEnzyme: crisprForEnzyme, ENZYMES: ENZYMES,
    UI_ENZYMES: UI_ENZYMES,
    windowsForTemp: windowsForTemp, effectiveWindows: effectiveWindows,
    saltShift: saltShift, PLACEMENTS: PLACEMENTS,
    dimerDg: dimerDg, hairpinDg: hairpinDg, checkDuplexes: checkDuplexes,
    hairpin3pDg: hairpin3pDg, hairpinCount: hairpinCount,
    dimerCount: dimerCount, dgEndThreshold: dgEndThreshold, nnDg: nnDg,
    duplexPenalty: duplexPenalty, bandPen: bandPen,
    scoreTerms: scoreTerms, crrnaKey: crrnaKey,
    constrain: constrain,
    candidates: candidates, design: design, setOligos: setOligos,
    findSites: findSites, annotateForLampSet: annotateForLampSet,
    matchPam: matchPam, pamMatchesPrefer: pamMatchesPrefer,
    rnaPairing: rnaPairing, effectiveCoreMin: effectiveCoreMin,
    runWithNotes: runWithNotes, parseInput: parseInput, rnd: rnd
  };

  root.LampCrispr = api;
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
})(typeof globalThis !== 'undefined' ? globalThis : this);
