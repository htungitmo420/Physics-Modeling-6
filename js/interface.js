(() => {
  "use strict";

  const compact = matchMedia("(max-width: 760px), (max-height: 555px)");
  const settings = document.getElementById("settings-dialog");
  const gridDetails = document.getElementById("grid-details");
  const syncSettings = () => {
    gridDetails.open = !compact.matches;
    if (compact.matches) {
      if (settings.open && !settings.matches(":modal")) settings.close();
      return;
    }
    if (settings.matches(":modal")) settings.close();
    if (!settings.open) settings.show();
  };
  compact.addEventListener("change", syncSettings);
  syncSettings();

  for (const button of document.querySelectorAll("[data-open-dialog]")) {
    const dialog = document.getElementById(button.dataset.openDialog);
    button.addEventListener("click", () => {
      if (!dialog.open) dialog.showModal();
    });
  }
  for (const button of document.querySelectorAll("[data-dialog-close]")) {
    const dialog = button.closest("dialog");
    button.addEventListener("click", () => dialog.close());
  }

  const list = document.querySelector(".view-tabs");
  const tabs = [...list.querySelectorAll("[role=tab]")];
  const singleView = matchMedia("(max-width: 919px), (max-height: 569px)");
  let selectedTab = tabs[0];
  function select(selected) {
    selectedTab = selected;
    const stacked = singleView.matches;
    list.hidden = !stacked;
    for (const tab of tabs) {
      const active = tab === selected;
      tab.setAttribute("aria-selected", String(active));
      tab.tabIndex = active ? 0 : -1;
      const panel = document.getElementById(tab.getAttribute("aria-controls"));
      panel.hidden = stacked && !active;
      if (stacked) {
        panel.setAttribute("role", "tabpanel");
        panel.setAttribute("aria-labelledby", tab.id);
        panel.tabIndex = 0;
      } else {
        panel.removeAttribute("role");
        panel.removeAttribute("aria-labelledby");
        panel.removeAttribute("tabindex");
      }
    }
  }
  singleView.addEventListener("change", () => select(selectedTab));
  select(selectedTab);
  list.addEventListener("click", event => {
    const button = event.target.closest("[role=tab]");
    if (button) select(button);
  });
  list.addEventListener("keydown", event => {
    const index = tabs.indexOf(event.target);
    if (index < 0) return;
    let next;
    switch (event.key) {
      case "ArrowLeft": next = (index + tabs.length - 1) % tabs.length; break;
      case "ArrowRight": next = (index + 1) % tabs.length; break;
      case "Home": next = 0; break;
      case "End": next = tabs.length - 1; break;
      default: return;
    }
    event.preventDefault();
    select(tabs[next]);
    tabs[next].focus();
  });
})();
