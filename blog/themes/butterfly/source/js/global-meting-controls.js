(function () {
    'use strict';

    const SELECTOR =
        'meting-js[data-global-meting-player="true"]';

    let player = null;
    let controls = null;
    let isHidden = false;

    // 创建控制按钮
    function createControls() {
        if (document.getElementById('global-meting-controls')) {
            controls = document.getElementById('global-meting-controls');
            return;
        }

        controls = document.createElement('div');
        controls.id = 'global-meting-controls';

        Object.assign(controls.style, {
            position: 'fixed',
            right: '20px',
            bottom: '20px',
            zIndex: '99999',
            display: 'none',
            gap: '8px',
            alignItems: 'center'
        });

        function addButton(label, title, action) {
            const btn = document.createElement('button');
            btn.textContent = label;
            btn.title = title;

            Object.assign(btn.style, {
                width: '36px',
                height: '36px',
                border: 'none',
                borderRadius: '50%',
                background: 'var(--card-bg, #fff)',
                color: 'var(--font-color, #333)',
                boxShadow: '0 2px 10px rgba(0,0,0,.2)',
                cursor: 'pointer',
                fontSize: '18px',
                fontWeight: 'bold'
            });

            btn.addEventListener('click', action);
            controls.appendChild(btn);
            return btn;
        }

        const hideBtn = addButton('−', '隱藏播放器', hidePlayer);
        const showBtn = addButton('♫', '展開播放器', showPlayer);
        const closeBtn = addButton('×', '關閉並暫停音樂', closePlayer);

        controls.hideBtn = hideBtn;
        controls.showBtn = showBtn;
        controls.closeBtn = closeBtn;

        document.body.appendChild(controls);
    }

    function updateControls() {
        if (!controls || !player) return;

        controls.style.display = 'flex';
        controls.hideBtn.style.display = isHidden ? 'none' : 'block';
        controls.closeBtn.style.display = isHidden ? 'none' : 'block';
        controls.showBtn.style.display = isHidden ? 'block' : 'none';
    }

    // 隐藏，但不暂停
    function hidePlayer() {
        if (!player) return;

        player.style.display = 'none';
        isHidden = true;
        updateControls();
    }

    // 重新展开
    function showPlayer() {
        if (!player) return;

        player.style.display = '';
        isHidden = false;
        updateControls();
    }

    // 关闭并暂停
    function closePlayer() {
        if (!player) return;

        if (player.aplayer) {
            player.aplayer.pause();
        }

        player.remove();
        player = null;
        isHidden = false;
        controls.style.display = 'none';
    }

    // 创建播放器
    function mountPlayer() {
        if (!/^\/music\/?$/.test(location.pathname)) return;

        const existing = document.querySelector(SELECTOR);

        if (existing) {
            player = existing;
            updateControls();
            return;
        }

        player = document.createElement('meting-js');

        player.setAttribute('data-global-meting-player', 'true');
        player.setAttribute('id', '17651175143');
        player.setAttribute('server', 'netease');
        player.setAttribute('type', 'playlist');
        player.setAttribute('fixed', 'true');
        player.setAttribute('autoplay', 'false');
        player.setAttribute('order', 'random');
        player.setAttribute('volume', '0.7');

        document.body.appendChild(player);

        isHidden = false;
        updateControls();
    }

    function init() {
        createControls();

        if (!window.customElements) return;

        customElements.whenDefined('meting-js')
            .then(mountPlayer);
    }

    window.addEventListener('load', init);
    document.addEventListener('pjax:complete', init);

    init();
})();
