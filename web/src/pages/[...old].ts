// One redirect page per old URL, written at the old path itself (e.g. intro.html). The hash is carried over.
import type { APIRoute, GetStaticPaths } from "astro";
import { redirects } from "../redirects";

export const getStaticPaths: GetStaticPaths = () =>
  Object.entries(redirects).map(([from, to]) => ({ params: { old: from }, props: { to } }));

export const GET: APIRoute = ({ props }) => {
  const base = import.meta.env.BASE_URL.replace(/\/?$/, "/");
  const to = base + (props.to as string);
  const html = `<!doctype html>
<html lang="ja"><head><meta charset="utf-8"><title>移動しました</title>
<link rel="canonical" href="${to}">
<meta name="robots" content="noindex">
<meta http-equiv="refresh" content="0; url=${to}">
<script>location.replace(${JSON.stringify(to)} + location.hash);</script>
</head><body><p><a href="${to}">${to}</a> に移動しました。</p></body></html>
`;
  return new Response(html, { headers: { "Content-Type": "text/html; charset=utf-8" } });
};
