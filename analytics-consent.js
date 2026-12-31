(function () {
  'use strict';

  var id = document.currentScript && document.currentScript.dataset.measurementId;
  if (!id || !/^G-[A-Z0-9]+$/.test(id)) return;

  var panel = document.getElementById('analytics-consent');
  var settings = document.getElementById('analytics-settings');
  var accept = document.getElementById('analytics-accept');
  var decline = document.getElementById('analytics-decline');
  if (!panel || !settings || !accept || !decline) return;

  var key = 'academic-analytics-consent';
  var started = false;
  function readConsent() {
    try { return localStorage.getItem(key); } catch (_) { return null; }
  }
  function saveConsent(value) {
    try { localStorage.setItem(key, value); } catch (_) { /* Storage may be disabled. */ }
  }
  function startAnalytics() {
    if (started) return;
    started = true;
    window['ga-disable-' + id] = false;
    window.dataLayer = window.dataLayer || [];
    window.gtag = function () { window.dataLayer.push(arguments); };
    window.gtag('js', new Date());
    window.gtag('config', id, {
      allow_google_signals: false,
      allow_ad_personalization_signals: false,
      page_location: location.origin + location.pathname
    });
    var script = document.createElement('script');
    script.async = true;
    script.src = 'https://www.googletagmanager.com/gtag/js?id=' + encodeURIComponent(id);
    document.head.appendChild(script);
  }
  function setConsent(value) {
    saveConsent(value);
    if (value === 'granted') {
      startAnalytics();
    } else {
      window['ga-disable-' + id] = true;
    }
    panel.hidden = true;
  }

  settings.addEventListener('click', function () { panel.hidden = !panel.hidden; });
  accept.addEventListener('click', function () { setConsent('granted'); });
  decline.addEventListener('click', function () { setConsent('denied'); });
  if (readConsent() === 'granted') {
    startAnalytics();
  } else if (readConsent() !== 'denied') {
    panel.hidden = false;
  }
}());
