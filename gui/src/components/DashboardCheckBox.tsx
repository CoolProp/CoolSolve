/**
 * DashboardCheckBox.tsx — the result of the static checker on a dashboard, with a button that copies
 * the fix-up prompt for the AI assistant that wrote it. Used by the Add dialog and the overlay pane.
 */

import { useState } from 'react';
import { AlertTriangle, Check, CheckCircle2, Copy, X } from 'lucide-react';
import type { DashboardCheckReport } from '../api/types';
import { copyToClipboard } from '../utils/includes';

interface DashboardCheckBoxProps {
  report: DashboardCheckReport;
  onClose?: () => void;
}

const MAX_SHOWN = 12;

export default function DashboardCheckBox({ report, onClose }: DashboardCheckBoxProps) {
  const [copied, setCopied] = useState(false);

  const copyFixup = async () => {
    await copyToClipboard(report.fixupPrompt);
    setCopied(true);
    window.setTimeout(() => setCopied(false), 1800);
  };

  return (
    <div className={`dash-check-box ${report.ok ? 'ok' : 'has-errors'}`}>
      <div className="dash-check-header">
        {report.ok && report.warnings === 0 ? (
          <span className="dash-check-ok">
            <CheckCircle2 size={14} /> Check passed — no issues found
          </span>
        ) : (
          <span className="dash-check-warn">
            <AlertTriangle size={14} /> {report.errors} error(s), {report.warnings} warning(s), {report.info} info
          </span>
        )}
        {report.fixupPrompt && (
          <button type="button" className="dashboard-bar-btn" onClick={() => { void copyFixup(); }}>
            {copied ? <Check size={12} /> : <Copy size={12} />}
            {copied ? 'Fix-up prompt copied' : 'Copy a fix-up prompt'}
          </button>
        )}
        {onClose && (
          <button type="button" className="dash-modal-close" onClick={onClose} aria-label="Hide the check">
            <X size={14} />
          </button>
        )}
      </div>
      {report.issues.length > 0 && (
        <ul className="dash-check-list">
          {report.issues.slice(0, MAX_SHOWN).map((iss, idx) => (
            <li key={idx} className={`sev-${iss.severity}`}>
              <strong>{iss.severity}</strong>
              {iss.line > 0 ? ` (line ${iss.line})` : ''} <code>{iss.element}</code>: {iss.message}
              {iss.suggestion ? <span className="dash-check-sugg"> — {iss.suggestion}</span> : null}
            </li>
          ))}
          {report.issues.length > MAX_SHOWN && <li>… and {report.issues.length - MAX_SHOWN} more</li>}
        </ul>
      )}
    </div>
  );
}
