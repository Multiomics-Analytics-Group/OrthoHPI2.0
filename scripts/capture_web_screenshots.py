'''
Screenshots of the four analyses of the app for the web resource figure, written to
paper/figures/web/ for scripts/build_web_interface_figure.py.

  start      the start page, with human and Trichinella spiralis picked
  network    View network, for T. cruzi in human at confidence 0.7, restricted to the heart
  parasites  Compare parasites, at the heatmap of the host interactors shared by each pair
  hosts      Compare hosts, at the interactions shared between and specific to each host

Each is the window as a user sees it, without the bar across the top.

Needs the app running and Playwright with Chromium, both in the streamlit environment:

  streamlit run app/OrthoHPI_Home.py --server.headless true --server.port 8599 --theme.base light
  ~/.venvs/streamlit/bin/python scripts/capture_web_screenshots.py
'''
import argparse
import os

from playwright.sync_api import sync_playwright

# the window the app is driven in; the whole page fits at this height, so the sticky side
# column keeps the filters and the section links in view
VIEWPORT = {'width': 1400, 'height': 1250}
# the bar across the top of the app, left out of every screenshot
TOP_BAR = 62
# the example of the network page, and the parasite whose hosts are compared
HOST, PARASITE, TISSUE = 'human', 'Trypanosoma cruzi', 'heart'
MULTI_HOST_PARASITE = 'Trichinella spiralis'
# how far below the top of the window a section heading is scrolled, and the room kept
# above it and below the section in the screenshot
HEADING_ROOM = 24
PAD = 16
# plotly's toolbar, which the pointer brings out over a chart
HIDE_MODEBAR = '.modebar{display:none !important}'


def wait(page):
    '''Until Streamlit has finished the run.'''
    page.wait_for_timeout(1000)
    page.wait_for_function("() => !document.querySelector('[data-testid=stStatusWidget]')", timeout=240000)
    page.wait_for_timeout(1500)


def shot(page, out, name, height=None):
    '''The window below the top bar.'''
    page.screenshot(path=f'{out}/{name}.png', clip={
        'x': 0, 'y': TOP_BAR, 'width': VIEWPORT['width'],
        'height': (height or VIEWPORT['height']) - TOP_BAR})


def pick(page, selector):
    '''Clicks a host card or a parasite of the organism picker on the start page.'''
    page.locator(selector).first.click()
    wait(page)


def open_analysis(page, name):
    page.get_by_role('button', name=name, exact=True).first.click()
    wait(page)


def back(page):
    page.get_by_role('button', name='Back to start').first.click()
    wait(page)


def section_shot(page, out, name, heading, below):
    '''
    The window at one section of a page: scrolled so that its heading sits just below the
    top, and cut off above the heading of the section after it.
    '''
    page.add_style_tag(content=HIDE_MODEBAR)
    box = page.get_by_role('heading', name=heading).first.bounding_box()
    page.mouse.wheel(0, box['y'] - TOP_BAR - HEADING_ROOM)
    page.wait_for_timeout(1500)
    top = page.get_by_role('heading', name=heading).first.bounding_box()['y'] - PAD
    end = page.get_by_role('heading', name=below).first.bounding_box()['y'] - PAD
    page.screenshot(path=f'{out}/{name}.png', clip={
        'x': 0, 'y': top, 'width': VIEWPORT['width'],
        'height': min(end, VIEWPORT['height']) - top})


def start_page(page, out):
    '''The start page, cropped to the end of the organism picker.'''
    picker = page.locator('div.hp').first.bounding_box()
    shot(page, out, 'start', height=picker['y'] + picker['height'] + 20)


def network_page(page, out):
    '''View network: the filters, the network and the body map of one host-parasite pair.'''
    open_analysis(page, 'View network')
    page.get_by_role('slider').first.focus()
    for _ in range(35):  # confidence 0.35 -> 0.70
        page.keyboard.press('ArrowRight')
    wait(page)
    page.get_by_label('Tissues').first.click()
    page.keyboard.type(TISSUE)
    page.wait_for_timeout(300)
    page.keyboard.press('Enter')
    page.keyboard.press('Escape')
    wait(page)
    page.wait_for_timeout(15000)  # the network lays itself out once the physics settle
    shot(page, out, 'network')


def parasites_page(page, out):
    '''Compare parasites: the host interactors shared between each pair of parasites.'''
    open_analysis(page, 'Compare parasites')
    section_shot(page, out, 'parasites', 'Overlap of the host interactors',
                 'Most common host orthologous groups')


def hosts_page(page, out):
    '''Compare hosts: the interactions shared between and specific to each host.'''
    open_analysis(page, 'Compare hosts')
    section_shot(page, out, 'hosts', 'Shared and host-specific interactions',
                 'Interactions per parasite and host orthologous group')


def capture(page, base, out):
    page.goto(base)
    wait(page)
    pick(page, f'div.hp-host:has-text("{HOST}")')
    pick(page, f'li[data-parasite="{MULTI_HOST_PARASITE}"]')
    start_page(page, out)
    hosts_page(page, out)
    back(page)
    parasites_page(page, out)
    back(page)
    pick(page, f'li[data-parasite="{PARASITE}"]')
    network_page(page, out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--url', default='http://localhost:8599')
    parser.add_argument('--out', default='paper/figures/web')
    args = parser.parse_args()

    os.makedirs(args.out, exist_ok=True)
    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page(viewport=VIEWPORT, device_scale_factor=2)
        capture(page, args.url, args.out)
        browser.close()
    print(f'Wrote the screenshots to {args.out}')
